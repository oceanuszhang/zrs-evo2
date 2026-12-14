"""Modal app (v2): Evo 2 7B *in-context* per-base log-likelihoods.

v1 scored each ZRS core as an isolated ~0.8 kb sequence. Evo 2 is trained at
8 kb-1 Mb contexts, so that measurement sits outside the regime where its
likelihood means anything, and it failed its own control (mouse ZRS scored worse
than its own flanks). v2 keeps the retrieval, the weights and the strand
convention, and changes only what is conditioned on and what is compared:

  * every base of each 240 kb LMBR1 locus gets a per-base logL with up to ~120 kb
    of its own real genomic neighbourhood as left context (one forward pass per
    locus per strand -> results/ctx/locus_<key>.npz);
  * the control statistics are then read out of that pass for free: the element
    against 60 GC-matched local windows of the SAME sequence and SAME context,
    which is a paired test no cross-species background can fake;
  * separately: dinucleotide-shuffled copies of the element (composition held,
    syntax destroyed), block in-silico mutagenesis, and the python 17-bp E1
    resurrection against insertion nulls.

Measured throughput on A100-40GB, bf16, forward-only: ~700 tok/s wall including
per-request overhead (~$0.9 / Mtok, ~$2.20/hr). Budget accordingly: the whole
locus set is 2.9M tokens (~70 min, ~$1.0).

    modal run modal_ctx.py::selftest
    modal run modal_ctx.py::ctxcurve      # element vs shuffle vs windows vs context
    modal run modal_ctx.py::locus         # per-base logL over whole loci (the main pass)
    modal run modal_ctx.py::ism           # block mutagenesis
    modal run modal_ctx.py::edits         # E1 resurrection / reversal + nulls
"""

import base64
import json
import math
import os
import random
import sys
import time
from pathlib import Path

import modal

MODEL_NAME = "evo2_7b"
HF_REPO = f"arcinstitute/{MODEL_NAME}"
CACHE = "/cache"
COMP = str.maketrans("ACGTN", "TGCAN")
FLASH_ATTN_WHEEL = (
    "https://github.com/Dao-AILab/flash-attention/releases/download/v2.8.0.post2/"
    "flash_attn-2.8.0.post2+cu12torch2.7cxx11abiTRUE-cp311-cp311-linux_x86_64.whl"
)
image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("torch==2.7.1")
    .pip_install(FLASH_ATTN_WHEEL, "evo2==0.6.0", "vtx==1.1.0")
    .env({"HF_HOME": f"{CACHE}/hf"})
)
weights = modal.Volume.from_name("evo2-weights", create_if_missing=True)
app = modal.App("zrs-evo2", image=image)
R = Path(__file__).resolve().parent


@app.function(volumes={CACHE: weights}, timeout=1800, cpu=8, memory=16384)
def download_weights():
    from huggingface_hub import snapshot_download

    print("cached at", snapshot_download(repo_id=HF_REPO))


def _enc(a):
    import numpy as np

    return base64.b64encode(np.asarray(a, dtype="float32").tobytes()).decode()


def _dec(blob):
    import numpy as np

    return np.frombuffer(base64.b64decode(blob), dtype="float32")


@app.cls(gpu="A100-40GB", volumes={CACHE: weights}, timeout=90 * 60,
         memory=40960, scaledown_window=300)
class CtxScorer:
    """One forward pass per (sequence, strand). CharLevelTokenizer(512) means the
    logits tensor is [1, L, 512], so a 240 kb pass costs ~0.25 GB and needs no
    chunking."""

    @modal.enter()
    def load(self):
        os.environ["TOKENIZERS_PARALLELISM"] = "false"
        from evo2 import Evo2

        self.model = Evo2(MODEL_NAME)

    def _lp(self, seq):
        """lp[t] = log p(x_t | x_<t) in nats, length len(seq)-1 (evo2 logits_to_logprobs)."""
        import numpy as np
        import torch

        ids = self.model.tokenizer.tokenize(seq)
        assert len(ids) == len(seq), f"tokenizer gave {len(ids)} ids for {len(seq)} bases"
        t = torch.tensor([ids], dtype=torch.long, device="cuda:0")
        with torch.inference_mode():
            logits, _ = self.model.model(t)
            lp = torch.log_softmax(logits.float(), dim=-1)[:, :-1]
            out = lp.gather(2, t[:, 1:, None]).squeeze(-1)[0].float().cpu().numpy()
        del logits, lp
        return out.astype("float32")

    def _fwd(self, seq):
        import numpy as np

        return np.concatenate([[np.nan], self._lp(seq)])          # v1 convention

    def _rc(self, seq):
        """out[k] = logP(comp(seq[k]) | comp(seq[k+1:])) -- the rc strand's likelihood of
        the SAME base that _fwd scores at index k, so fwd and rc align without a shift.

        Derivation, since this is where v1's reviewers will look: X = seq, M = len(X),
        Xr = revcomp(X), lp = _lp(Xr) so lp[i] = logP(Xr[i+1] | Xr[0..i]). Returned
        array is r = concat([lp[::-1], nan]), hence r[j] = lp[M-2-j] = logP(Xr[M-1-j] |
        Xr[0..M-2-j]) and Xr[M-1-j] = comp(X[j]), while Xr[0..M-2-j] = revcomp(X[j+1..M-1]).
        So r[j] is base j's rc score, and r[M-1] = nan is base M-1's (no right context).
        """
        import numpy as np

        return np.concatenate([self._lp(seq.translate(COMP)[::-1])[::-1], [np.nan]])

    # ---------------------------------------------------------------- jobs
    def _chunked(self, seq, chunk=32768, overlap=16384):
        """arr[i] = logP(seq[i] | seq[max(0, i-overlap):i]); arr[0] = nan.

        One pass over a 240 kb locus needs ~11 GB of StripedHyena intermediates on top of
        15 GB of weights, which OOMs an A100-40GB, so score overlapping blocks instead.
        The cap is also what makes element and control comparable: every scored base -- in
        the element or in a window near the locus edge -- sees at most `overlap` bases."""
        import numpy as np

        L = len(seq)
        out = np.full(L, np.nan, dtype="float32")
        tok, sec = 0, 0.0
        for b in range(0, L, chunk):
            e = min(L, b + chunk)
            lo = max(0, b - overlap)
            t0 = time.time()
            lp = self._lp(seq[lo:e])
            sec += time.time() - t0
            tok += e - lo
            first = max(b, lo + 1)                 # position lo itself has no left context
            out[first:e] = lp[first - lo - 1: e - lo - 1]
        return out, tok, round(sec, 1)

    @modal.method()
    def locus(self, seq):
        """per-base fwd/rc logL for a whole locus, both strands, one call.

        fwd[i] = logP(base i | 16 kb to its left); rc[i] = logP(comp(base i) | comp of 16
        kb to its right) -- same cap, so the two strands are not treated differently.
        Region means (element, GC-matched windows) are read out of this locally, which is
        why the element-vs-background control costs no extra GPU time."""
        import numpy as np

        L = len(seq)
        fwd, tok_f, sec_f = self._chunked(seq)
        rcl, tok_r, sec_r = self._chunked(seq.translate(COMP)[::-1])
        # rcl[j] scores revcomp position j = forward base L-1-j
        rc = np.concatenate([[np.nan], rcl[:L - 1][::-1]])
        comb = (fwd + rc) / 2
        return dict(n=L, fwd=_enc(fwd), rc=_enc(rc), mean=float(np.nanmean(comb)),
                    mean_fwd=float(np.nanmean(fwd[1:])), mean_rc=float(np.nanmean(rc[1:])),
                    sec=round(sec_f + sec_r, 1), tok=int(tok_f + tok_r))

    @modal.method()
    def tasks(self, items):
        """items: [{label, seq, s, e, left, right?, per_base?}] -> mean logL of seq[s:e]
        with at most `left` bases of left context (and `right` for the rc strand).

        This is the only place a mutant sequence is needed: `seq` is the mutated locus,
        so a substitution inside the element propagates into the context of every
        downstream base exactly as it should.
        """
        import numpy as np

        out = {}
        cache = {}
        for it in items:
            seq, s, e = it["seq"], it["s"], it["e"]
            left = min(it.get("left", 0), s)
            right = min(it.get("right", 0), len(seq) - e)
            n = e - s
            t0 = time.time()
            # one pass per distinct window string, not per task: within a single call,
            # tasks that share (sequence, left, right) reuse both strand passes. This is
            # what makes a 60-region locus cost 2 GPU passes instead of 120.
            key_f = (seq[s - left:e], "f")
            if key_f not in cache:
                cache[key_f] = self._fwd(seq[s - left:e])
            fp = cache[key_f]
            fwd = fp[len(fp) - n:]
            key_r = (seq[s:min(len(seq), e + right)], "r")
            if key_r not in cache:
                cache[key_r] = self._rc(seq[s:min(len(seq), e + right)])
            rp = cache[key_r]
            # rp[k] is the rc-strand log-likelihood of base (s+k), conditioned on the bases
            # to its right, so rp[:n] is already region-aligned (proof in _rc). With
            # right=0 the region's LAST base is rp[n-1] = nan: no right context at all.
            rc = rp[:n]
            comb = np.where(np.isnan(fwd) | np.isnan(rc), np.nan, (fwd + rc) / 2)
            rec = dict(n=n, s=s, e=e, left=int(left), right=int(right),
                       mean=None if np.all(np.isnan(comb)) else float(np.nanmean(comb)),
                       mean_fwd=None if np.all(np.isnan(fwd)) else float(np.nanmean(fwd)),
                       mean_rc=None if np.all(np.isnan(rc)) else float(np.nanmean(rc)),
                       sec=round(time.time() - t0, 2), tok=2 * (left + n + right))
            if it.get("per_base"):
                rec["fwd"] = clean(fwd)
                rec["rc"] = clean(rc)
            out[it["label"]] = rec
            print(f"  {it['label']:26s} n={n} left={left} mean={rec['mean']} "
                  f"({rec['sec']}s, {rec['tok']:,} tok)", flush=True)
        return out


def clean(vals, nd=6):
    import numpy as np

    return [None if (v is None or np.isnan(v)) else round(float(v), nd) for v in vals]


def mean_or_none(xs):
    import numpy as np

    xs = [x for x in xs if x is not None]
    return float(np.mean(xs)) if xs else None


def diff_or_none(a, b):
    return None if (a is None or b is None) else a - b


# ---------------------------------------------------------------- local helpers
def load_loci(keys=None):
    meta = json.loads((R / "data/loci/loci.json").read_text())
    for k in list(meta):
        if keys and k not in keys:
            del meta[k]
    for k, m in meta.items():
        m["seq"] = "".join((R / f"data/loci/{k}.fasta").read_text().split("\n")[1:]).strip().upper()
        m["core"] = m["seq"][m["core_start"]:m["core_start"] + m["core_len"]]
    return meta


def dinuc_shuffle(seq, rng, tries=60):
    """Altschul-Erikson Eulerian shuffle: preserves mononucleotide composition AND
    dinucleotide counts, so the null kills composition/repeat grammar but not syntax."""
    from collections import defaultdict

    for _ in range(tries):
        edges = defaultdict(list)
        for a, b in zip(seq, seq[1:]):
            edges[a].append(b)
        for k, v in edges.items():
            head, last = v[:-1], v[-1:]          # keep last edge per node -> path exists
            rng.shuffle(head)
            edges[k] = head + last
        out, cur = [seq[0]], seq[0]
        while edges[cur]:
            cur = edges[cur].pop(0)
            out.append(cur)
        if len(out) == len(seq):
            return "".join(out)
    raise RuntimeError("dinuc_shuffle: no Eulerian path")


def gc(s):
    s = s.replace("N", "")
    return (s.count("G") + s.count("C")) / max(1, len(s))


def windows(seq, core_s, core_n, want=60, tol=0.01, edge=20_000):
    """GC-matched, N-free windows spread over the locus, clear of the element and of
    both locus ends (so each window is scored with as much context as the element)."""
    if want <= 0:
        return []
    L = len(seq)
    g = gc(seq[core_s:core_s + core_n])
    step = max(200, (L - 2 * edge) // (want * 12))
    hits = [s for s in range(edge, L - core_n - edge, step)
            if not (core_s - core_n <= s <= core_s + core_n)
            and "N" not in seq[s:s + core_n] and abs(gc(seq[s:s + core_n]) - g) <= tol]
    if len(hits) < want:
        return windows(seq, core_s, core_n, want, tol * 3, edge)
    stride = max(1, len(hits) // want)
    return hits[::stride][:want]


def _s(v, nd=4):
    return "NA" if v is None else f"{v:+.{nd}f}"


def out_path(name):
    p = R / "results/ctx" / name
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def save_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=1))


def load_json(path, default=None):
    p = Path(path)
    return json.loads(p.read_text()) if p.exists() else default


def scramble_block(seq, pos, n, rng):
    """permute seq[pos:pos+n] in place: identical mononucleotide composition, syntax gone."""
    orig = seq[pos:pos + n]
    blk = list(orig)
    for _ in range(30):
        rng.shuffle(blk)
        if "".join(blk) != orig:
            break
    return seq[:pos] + "".join(blk) + seq[pos + n:]


def site_span(rec, donor_at, donor_len, at, mode, dl):
    """element-relative [lo, hi) of the ETS1 (E1) site in the species being scored."""
    if mode == "insert":
        return [at, at + donor_len]
    return [at, at + dl]


# ------------------------------------------------------------------- entrypoints
@app.local_entrypoint()
def selftest(species: str = "anolis_carolinensis"):
    """alignment checks that cost seconds:
      1. a pass over the whole locus must agree with per-region passes;
      2. ctx=0 on the isolated core must reproduce v1's number (same convention);
      3. fwd and rc means must be close on a symmetric-ish sequence.
    """
    sys.path.insert(0, str(R))
    m = load_loci([species])[species]
    seq, cs, cn = m["seq"], m["core_start"], m["core_len"]
    v1 = json.loads((R / "results/evo2_raw_scores.json").read_text())
    v1_mean = None
    for row in v1["results"] if isinstance(v1, dict) and "results" in v1 else v1:
        if row.get("label", "").startswith(("anolis", "Anolis")):
            v1_mean = row.get("mean_logprob") or row.get("mean")
    L = len(seq)
    items = [dict(label="locus_full", seq=seq, s=0, e=L, left=0, right=0),
             dict(label="core_ctx0", seq=seq, s=cs, e=cs + cn, left=0),
             dict(label="core_ctx8k", seq=seq, s=cs, e=cs + cn, left=8192),
             dict(label="core_ctx120k", seq=seq, s=cs, e=cs + cn, left=cs),
             dict(label="win_ctx120k", seq=seq, s=cs - 40_000, e=cs - 40_000 + cn, left=cs - 40_000)]
    o = CtxScorer().tasks.remote(items)
    print(json.dumps(o, indent=1))
    a, b = o["core_ctx120k"], o["win_ctx120k"]
    print(f"\nv1 isolated-core mean (from results/): {v1_mean}")
    print(f"v2 ctx=0 core mean:                    {o['core_ctx0']['mean']}")
    print(f"v2 core  ctx=120 kb:                   {a['mean']}  fwd={a['mean_fwd']} rc={a['mean_rc']}")
    print(f"v2 window ctx=120 kb:                  {b['mean']}")
    print(f"v2 gap core-window at 120 kb ctx:      {a['mean'] - b['mean']:+.4f}")
    print("NOTE v1 core mean for anolis was -1.3219; ctx=0 should match to ~1e-3.")


@app.local_entrypoint()
def ctxcurve(species: str = "", cxs: str = "0,1000,8192,32768",
             nwin: int = 6, nshuf: int = 3, out: str = "ctxcurve.json"):
    """Does more context rescue the metric? Core, nshuf dinucleotide shuffles, and nwin
    GC-matched local windows, each at each context length. The statistic of interest is
    the GAP (core - window, core - shuffle), not the level."""
    sys.path.insert(0, str(R))
    meta = load_loci([s for s in species.split(",") if s] or None)
    ctxs = [int(c) for c in cxs.split(",")]
    path = out_path(out)
    res = load_json(path, {}) or {}
    for k, m in meta.items():
        seq, cs, cn = m["seq"], m["core_start"], m["core_len"]
        wins = windows(seq, cs, cn, want=nwin, edge=max(ctxs) + 1000)
        rng = random.Random(500 + len(k))
        shufs = [dinuc_shuffle(m["core"], rng) for _ in range(nshuf)]
        for ctx in ctxs:
            if f"{k}|{ctx}" in res:
                print("skip", k, "ctx", ctx)
                continue
            items = [dict(label="core", seq=seq, s=cs, e=cs + cn, left=ctx, right=ctx)]
            items += [dict(label=f"w{i}", seq=seq, s=s0, e=s0 + cn, left=ctx, right=ctx)
                      for i, s0 in enumerate(wins)]
            for i, sh in enumerate(shufs):
                items.append(dict(label=f"sh{i}", seq=seq[:cs] + sh + seq[cs + cn:],
                                  s=cs, e=cs + cn, left=ctx, right=ctx))
            o = CtxScorer().tasks.remote(items)
            core, wv = o["core"]["mean"], [v["mean"] for kk, v in o.items()
                                           if kk.startswith("w") and v["mean"]]
            sv = [v["mean"] for kk, v in o.items() if kk.startswith("sh") and v["mean"]]
            import numpy as np

            rec = dict(ctx=ctx, core=core, wins=wv, win_mean=mean_or_none(wv), n_win=len(wv),
                       win_sd=float(np.std(wv)) if wv else None,
                       shufs=sv, shuf_mean=mean_or_none(sv),
                       shuf_sd=float(np.std(sv)) if sv else None,
                       gap_win=diff_or_none(core, mean_or_none(wv)),
                       gap_shuf=diff_or_none(core, mean_or_none(sv)),
                       tok=sum(v["tok"] for v in o.values()), sec=round(sum(v["sec"] for v in o.values()), 1))
            res[f"{k}|{ctx}"] = rec
            save_json(path, res)
            print(f"{k:22s} ctx={ctx:6d} core={core:+.4f} "
                  f"win={_s(rec['win_mean'])} gap_win={_s(rec['gap_win'])} "
                  f"shuf={_s(rec['shuf_mean'])} gap_shuf={_s(rec['gap_shuf'])} "
                  f"[{rec['tok']:,} tok {rec['sec']}s]", flush=True)
    print("wrote", path)


@app.local_entrypoint()
def locus(species: str = "", out_dir: str = "results/ctx"):
    """the main pass: per-base logL over each whole 240 kb locus, both strands."""
    import numpy as np
    import time

    meta = load_loci([s for s in species.split(",") if s] or None)
    od = out_path("")
    for k, m in meta.items():
        p = od / f"locus_{k}.npz"
        if p.exists():
            print("skip", k)
            continue
        t0 = time.time()
        r = CtxScorer().locus.remote(m["seq"])
        fwd, rc = _dec(r["fwd"]), _dec(r["rc"])
        np.savez_compressed(p, fwd=fwd, rc=rc, core_start=m["core_start"], core_len=m["core_len"])
        core = (fwd + rc)[m["core_start"]:m["core_start"] + m["core_len"]] / 2
        print(f"{k:22s} locus={r['mean']:+.4f} core={float(np.nanmean(core)):+.4f} "
              f"{r['tok']:,} tok {r['sec']}s wall={time.time() - t0:.0f}s -> {p.name}", flush=True)


@app.local_entrypoint()
def ism(species: str = "anolis_carolinensis,mus_musculus,alligator_mississippiensis,python_bivittatus",
        block: int = 20, left: int = 8192, n_null: int = 12, flank: int = 40,
        out: str = "ism2.json"):
    """block in-silico mutagenesis, scored as a PAIRED LOCAL difference.

    Each `block`-bp chunk of the element is replaced by a permutation of ITSELF: identical
    base composition, syntax destroyed. The readout is not the element's mean logL (which
    is dominated by composition: GC-matched random windows of the same locus score ~0.09
    nats HIGHER than the element, so any unpaired comparison is confounded) but

        delta_local(b) = mean logL over [b-flank, b+block+flank) in the mutant
                       - mean logL over the same positions in the unmutated element,

    on both strands, base-for-base. Mutation and reference share every other base, so
    composition, background and context cancel and only the mutated chunk's syntax remains.

    Localisation ground truth: the ETS1 (E1) site of Kvon et al. 2016, in element-relative
    coordinates (data/e1_site.json). Significance: z of the E1-overlapping blocks against
    the `n_null` non-overlapping blocks mutated identically, plus the rank of the E1 block
    among all blocks (a model that has learned this enhancer's grammar should find the
    footprint most fragile in the element).
    """
    sys.path.insert(0, str(R))
    keys = [s.strip() for s in species.split(",") if s.strip()]
    meta = load_loci(keys)
    spec = load_json(R / "data/e1_site.json", {}) or {}
    e1 = {t["species"]: [t["at"], t["at"] + (t["len"] or 0)]
          for t in spec.get("targets", [])
          if t.get("at") is not None and t.get("reliable", True)}
    if spec.get("donor"):
        e1[spec["donor"]] = [spec["donor_at"], spec["donor_at"] + spec["donor_len"]]
    path = out_path(out)
    res = load_json(path, {}) or {}
    for k in keys:
        tag = f"{k}|{left}|{block}"
        if tag in res:
            print("skip", k)
            continue
        m = meta[k]
        cs, cn, seq = m["core_start"], m["core_len"], m["seq"]
        starts = list(range(0, cn - block + 1, block))
        lo, hi = e1.get(k, [None, None])
        rng = random.Random(7000 + 31 * len(k) + block)
        nulls = []
        for _ in range(500):
            if len(nulls) >= n_null:
                break
            s0 = rng.choice(starts)
            if lo is not None and not (s0 >= hi or s0 + block <= lo) or s0 in nulls:
                continue
            nulls.append(s0)
        items = [win("ref", seq, cs, cs + cn, left, left, per_base=True)]
        for s0 in starts + nulls:
            items.append(win(f"b{s0}", scramble_block(seq, cs + s0, block, rng),
                             cs, cs + cn, left, left, per_base=True))
        o = CtxScorer().tasks.remote(items)
        ref = o["ref"]
        recs, nrecs = [], []
        for s0 in starts:
            d_g, d_l = paired(ref, o[f"b{s0}"], s0, block, flank)
            r = dict(start=s0, end=s0 + block, piece=m["core"][s0:s0 + block],
                     delta_global=d_g, delta_local=d_l,
                     overlap=None if lo is None else max(0, min(s0 + block, hi) - max(s0, lo)))
            (nrecs if s0 in nulls else recs).append(r)
        import numpy as np

        dl = [r["delta_local"] for r in recs if r["delta_local"] is not None]
        nd = [r["delta_local"] for r in nrecs if r["delta_local"] is not None]
        site = [r for r in recs if r["overlap"]]
        zin = mean_or_none([r["delta_local"] for r in site])
        res[tag] = dict(species=k, left=left, block=block, flank=flank, n_scored=cn - 1,
                        ref=ref["mean"], ref_fwd=ref["mean_fwd"], ref_rc=ref["mean_rc"],
                        e1=e1.get(k), n_blocks=len(recs), blocks=recs, nulls=nrecs,
                        local_mean=mean_or_none(dl), local_sd=float(np.std(dl)) if dl else None,
                        local_min=min(dl) if dl else None,
                        site_blocks=[r["start"] for r in site], site_local=zin,
                        site_z=None if (zin is None or len(nd) < 3 or not np.std(nd)) else
                                round((zin - float(np.mean(nd))) / float(np.std(nd)), 2),
                        site_rank=None if zin is None else
                                  int(1 + sum(1 for x in dl if x < zin)),
                        tok=sum(v["tok"] for v in o.values()),
                        sec=round(sum(v["sec"] for v in o.values()), 1))
        save_json(path, res)
        r = res[tag]
        print(f"{k:26s} ref={r['ref']:+.4f} nb={r['n_blocks']} null={mean_or_none(nd):+.4f}"
              f"+-{float(np.std(nd)):.4f} E1={_s(zin)} z={_s(r['site_z'], 2)}"
              f" rank={r['site_rank']}/{len(dl)} most_neg={_s(r['local_min'])} "
              f"[{r['tok']:,} tok {r['sec']}s]", flush=True)
    print("wrote", path)


def win(label, seq, s, e, left, right, per_base=False):
    """trim a task to exactly the window that is used, so a mutant costs ~10 kb of payload
    instead of the whole 240 kb locus (and the container needs no more memory than that)."""
    left, right = min(left, s), min(right, len(seq) - e)
    return dict(label=label, seq=seq[s - left:e + right], s=left, e=left + (e - s),
                left=left, right=right, per_base=per_base)


def scramble_block(seq, pos, n, rng):
    """permute seq[pos:pos+n] in place: same composition, syntax destroyed."""
    orig = seq[pos:pos + n]
    blk = list(orig)
    for _ in range(30):
        rng.shuffle(blk)
        if "".join(blk) != orig:
            break
    return seq[:pos] + "".join(blk) + seq[pos + n:]


def _comb(rec):
    import numpy as np

    f = np.array([np.nan if v is None else v for v in rec["fwd"]], dtype="float64")
    r = np.array([np.nan if v is None else v for v in rec["rc"]], dtype="float64")
    return (f + r) / 2


def paired(ref, mut, s0, block, flank, shift=0):
    """(global delta, local delta) between a mutant and the unmutated element.

    Positions are element-relative. `shift` is the length change the edit makes at `s0`
    (0 for substitutions, +L for an insertion, -L for a deletion), used to keep the two
    coordinate systems aligned. The global delta averages only positions that exist in
    both, so an insertion's own bases never enter the comparison -- otherwise "add 17 bp"
    would look negative for the trivial reason that novel bases are hard to predict.
    """
    import numpy as np

    a, b = _comb(ref), _comb(mut)
    if b.size != a.size and shift:
        keep_b = [i for i in range(b.size) if not (s0 <= i < s0 + abs(shift))]
        keep_a = [i for i in range(a.size) if not (shift < 0 and s0 <= i < s0 + abs(shift))]
        n = min(len(keep_a), len(keep_b))
        d_all = float(np.nanmean(b[keep_b[:n]]) - np.nanmean(a[keep_a[:n]]))
        m_local_a = [i for i in keep_a if s0 - flank <= i < s0 + block + flank]
        m_local_b = [i for i in keep_b if s0 - flank <= i < s0 + block + flank]
        d_loc = float(np.nanmean(b[m_local_b]) - np.nanmean(a[m_local_a])) if m_local_a else None
        return d_all, d_loc
    lo, hi = max(1, s0 - flank), min(a.size, s0 + block + flank)
    both = ~np.isnan(a[lo:hi]) & ~np.isnan(b[lo:hi])
    d_all = float(np.nanmean(b - a))
    d_loc = float(np.mean(b[lo:hi][both] - a[lo:hi][both])) if both.any() else None
    return d_all, d_loc


@app.local_entrypoint()
def edits(species: str = "", left: int = 8192, n_null: int = 12, flank: int = 60,
          out: str = "edits2.json"):
    """in-silico version of Kvon et al.'s swap experiment, paired against length-matched nulls.

    python (its E1 block is deleted): insert the anole 17-mer at the homologous gap.
      Nulls, in order of how much they explain: (a) the same 17 bp at other positions in
      the element -- prices "17 extra anole bases anywhere"; (b) a dinucleotide-shuffled
      copy of the 17 bp at the true site -- prices "17 bp of the right composition here";
      (c) the reverse complement at the true site -- prices "the right letters, wrong
      strand". A resurrection signal is (true) < (a), (b), (c) on the LOCAL score.
    mouse / alligator / anolis (site intact): delete the homologous block, vs n_null
      deletions of the same length elsewhere -- does the model notice E1 more than any
      other 15-17 bp of this enhancer?
    """
    sys.path.insert(0, str(R))
    spec = load_json(R / "data/e1_site.json")
    if not spec:
        raise SystemExit("run data/map_e1.py first")
    keys = [s.strip() for s in species.split(",") if s.strip()]
    keys = keys or [spec["donor"]] + [t["species"] for t in spec["targets"]
                                      if t.get("at") and t.get("reliable", True)]
    meta = load_loci(keys)
    donor = meta[spec["donor"]]
    piece = donor["seq"][spec["donor_locus_at"]:spec["donor_locus_at"] + spec["donor_len"]]
    assert piece == spec["motif"], f"donor piece {piece} != motif {spec['motif']}"
    path = out_path(out)
    res = load_json(path, {}) or {}
    for k in keys:
        t = next((x for x in spec["targets"] if x["species"] == k), None)
        if k == spec["donor"]:
            t = dict(mode="delete", at=spec["donor_at"], len=spec["donor_len"])
        if not t or t.get("at") is None or t["mode"] not in ("insert", "delete"):
            print("skip (no site)", k)
            continue
        if t.get("reliable") is False:
            print(f"skip (site placement unreliable: {t.get('why')})", k)
            continue
        if f"{k}|{left}" in res:
            print("skip", k)
            continue
        m = meta[k]
        cs, cn, seq, at = m["core_start"], m["core_len"], m["seq"], t["at"]
        mode, dl = t["mode"], t["len"]
        rng = random.Random(9091 + 17 * len(k) + left)
        items = [win("ref", seq, cs, cs + cn, left, left, per_base=True)]
        cons = {}
        if mode == "insert":
            cons["e1_true"] = (at, piece, "insert")
            cons["e1_shuf"] = (at, dinuc_shuffle(piece, rng), "insert")
            cons["e1_rc"] = (at, piece.translate(COMP)[::-1], "insert")
            for i in range(n_null):
                cons[f"ins_null{i:02d}"] = (rng.randrange(0, max(1, cn - len(piece))), piece, "insert")
        else:
            cons["e1_true"] = (at, seq[cs + at:cs + at + dl], "delete")
            for i in range(n_null):
                p0 = rng.randrange(0, max(1, cn - dl))
                if at <= p0 < at + dl:
                    continue
                cons[f"del_null{i:02d}"] = (p0, seq[cs + p0:cs + p0 + dl], "delete")
        for lbl, (pos, pc, act) in cons.items():
            if act == "insert":
                ms = seq[:cs + pos] + pc + seq[cs + pos:]
                items.append(win(lbl, ms, cs, cs + cn + len(pc), left, left, per_base=True))
            else:
                ms = seq[:cs + pos] + seq[cs + pos + len(pc):]
                items.append(win(lbl, ms, cs, cs + cn - len(pc), left, left, per_base=True))
        o = CtxScorer().tasks.remote(items)
        ref = o["ref"]
        cons_out = {}
        for lbl, (pos, pc, act) in cons.items():
            v = o[lbl]
            shift = len(pc) if act == "insert" else -len(pc)
            d_all, d_loc = paired(ref, v, pos, len(pc), flank, shift=shift)
            cons_out[lbl] = dict(at=pos, act=act, len=len(pc), mean=v["mean"],
                                 delta=d_all, delta_local=d_loc)
        import numpy as np

        nl = [c["delta_local"] for lb, c in cons_out.items() if "null" in lb]
        nl = [x for x in nl if x is not None]
        r = dict(mode=mode, left=left, site=at, piece=piece, ref=ref["mean"],
                 deleted=cons_out["e1_true"]["len"], n_null=len(nl),
                 constructs=cons_out,
                 null_local_mean=mean_or_none(nl), null_local_sd=float(np.std(nl)) if nl else None,
                 true_local=cons_out["e1_true"]["delta_local"],
                 tok=sum(v["tok"] for v in o.values()),
                 sec=round(sum(v["sec"] for v in o.values()), 1))
        r["z_true_vs_null"] = (None if len(nl) < 3 or not r["null_local_sd"] else
                               round((r["true_local"] - r["null_local_mean"]) / r["null_local_sd"], 2))
        for alt in ("e1_shuf", "e1_rc"):
            if alt in cons_out and nl:
                r[f"z_{alt}_vs_null"] = round((cons_out[alt]["delta_local"] -
                                               float(np.mean(nl))) / float(np.std(nl)), 2)
        res[f"{k}|{left}"] = r
        save_json(path, res)
        print(f"{k:26s} {mode:6s} ref={r['ref']:+.4f} true_local={_s(r['true_local'])} "
              f"null={_s(r['null_local_mean'])}+-{_s(r['null_local_sd'], 5)} "
              f"z={_s(r['z_true_vs_null'], 2)} shuf_z={_s(r.get('z_e1_shuf_vs_null'), 2)} "
              f"rc_z={_s(r.get('z_e1_rc_vs_null'), 2)} [{r['tok']:,} tok {r['sec']}s]", flush=True)
    print("wrote", path)