"""Compile the contextual-likelihood controls into the paper's tables.

    python analysis/contextual_stats.py     # -> results/controls.md + 3 CSVs

Run A  construct validity  results/ctx/ctxcurve2.json
       Core ZRS vs 20 GC-matched windows spread across its own 240 kb locus (clear of
       the element, >=9 kb from either end), and vs its own dinucleotide shuffle, at
       context 0 / 1k / 8k bp.
Run B  sensitivity map     results/ctx/ism2.json
       Block in-silico mutagenesis; does the loss concentrate on the 17 bp ETS1
       (E1) site, the element's activity-critical core in vivo?
Run C  resurrection        results/ctx/edits2.json
       Anole 17-mer inserted into the snake gap (and site deletions in the species that
       carry it), scored against position-matched and composition-matched
       (dinucleotide shuffle / reverse complement) nulls.

E1 = CAAGGAAGTTACCTCAG, the ETS-motif block inside the 17 bp that is deleted from the ZRS of every
snake examined and whose reintroduction into the python enhancer reinstated full limb-bud activity
in transgenic mice and rescued limb development of the knock-in allele (Kvon et al. 2016, Cell
167:633; PMID 27768887). Note that E1 alone is not individually sufficient: its loss in mouse does
not alter limb-bud expression, and the boa ZRS is active without E0 and E1 (Kvon et al. 2016,
citing Lettice et al. 2012). Coordinates come from data/e1_site.json (data/map_e1.py), which
also records how confidently each site can be placed; constructs are reported only for
species whose site survives that audit.
"""

import json
import statistics as st
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CTX = ROOT / "results" / "ctx"
LIMB = {"mus_musculus": "limbed", "alligator_mississippiensis": "limbed",
        "anolis_carolinensis": "limbed", "python_bivittatus": "vestigial",
        "thamnophis_sirtalis": "limbless", "notechis_scutatus": "limbless"}
ORDER = ["mus_musculus", "anolis_carolinensis", "alligator_mississippiensis",
         "python_bivittatus", "thamnophis_sirtalis", "notechis_scutatus"]


def load(name):
    p = CTX / name
    return json.loads(p.read_text()) if p.exists() else {}


def rank(rows):
    return sorted(rows, key=lambda r: ORDER.index(r["species"]))


def run_a():
    out = []
    for key, v in load("ctxcurve2.json").items():
        out.append(dict(species=key.split("|")[0], limb=LIMB[key.split("|")[0]], ctx=v["ctx"],
                        core=v["core"], win_mean=v["win_mean"], win_sd=v["win_sd"], n_win=v["n_win"],
                        shuf_mean=v["shuf_mean"], gap_win=v["gap_win"], gap_shuf=v["gap_shuf"],
                        tokens=v["tok"]))
    df = pd.DataFrame(rank(out))
    return df.sort_values(["ctx", "species"])


def run_b():
    out = []
    for v in load("ism2.json").values():
        out.append(dict(species=v["species"], limb=LIMB[v["species"]], block=v["block"],
                        flank=v["flank"], n_blocks=v["n_blocks"], ref=v["ref"],
                        null_mean=v["local_mean"], null_sd=v["local_sd"], null_min=v["local_min"],
                        e1_mean=v["site_local"], z=v["site_z"], rank_of_worst=v["site_rank"],
                        e1_span=v["e1"], tokens=v["tok"]))
    return pd.DataFrame(rank(out))


def sites():
    """site placement audit from data/e1_site.json (see data/map_e1.py)."""
    spec = json.loads((ROOT / "data" / "e1_site.json").read_text())
    return spec, {t["species"]: t for t in spec["targets"]}


def run_c():
    spec, T = sites()
    out, skipped = [], []
    for key, v in load("edits2.json").items():
        sp = key.split("|")[0]
        t = T.get(sp, {})
        if t.get("reliable") is False:
            skipped.append(dict(species=sp, edit=v["mode"], site=v["site"], why=t["why"]))
            continue
        c = v["constructs"]
        site, shuf, rc = c.get("e1_true"), c.get("e1_shuf"), c.get("e1_rc")
        nulls = [r["delta_local"] for k, r in c.items() if k.startswith(("del_null", "ins_null"))]
        mu, sd = (st.mean(nulls), st.stdev(nulls)) if len(nulls) > 1 else (None, None)
        z = lambda x: None if (x is None or mu is None or not sd) else (x["delta_local"] - mu) / sd
        out.append(dict(species=sp, limb=LIMB[sp], edit=v["mode"],
                        piece=v["piece"], site=v["site"], n_null=len(nulls),
                        mapped_by=t.get("at_source", "donor"), gap_run=t.get("gap_run"),
                        matched=t.get("matched"), anchor_at=t.get("anchor_at"),
                        anchor_mm=t.get("anchor_mm"),
                        true_local=site["delta_local"], true_z=z(site),
                        shuf_local=None if shuf is None else shuf["delta_local"],
                        shuf_z=None if shuf is None else z(shuf),
                        rc_local=None if rc is None else rc["delta_local"],
                        rc_z=None if rc is None else z(rc),
                        null_mean=mu, null_sd=sd))
    return pd.DataFrame(rank(out)), skipped


def f(x, n=4):
    return "  —  " if x is None or (isinstance(x, float) and np.isnan(x)) else f"{x:+.{n}f}"


def main():
    A, B = run_a(), run_b()
    C, C_skipped = run_c()
    spec, T = sites()
    L = ["# Contextual-likelihood controls — Evo 2 7B on Modal\n",
         "All quantities are nats/base unless noted. Positive Δ = mutation raises likelihood "
         "(element looks *less* surprising); negative Δ = mutation lowers it.\n"]

    L.append("## A. Construct validity: is the validated core *more* predictable than its neighborhood?\n")
    L.append("| species | limb state | context | core | GC-matched windows | Δ(core−win) | dinuc shuffle | Δ(core−shuf) |")
    L.append("|---|---|--:|--:|--:|--:|--:|--:|")
    for r in A.itertuples():
        L.append(f"| {r.species} | {r.limb} | {r.ctx} bp | {r.core:.4f} | {r.win_mean:.4f} | {f(r.gap_win)} | "
                 f"{r.shuf_mean:.4f} | {f(r.gap_shuf)} |")
    top = A[A.ctx == A.ctx.max()]
    lim = top[top.limb != "limbless"]
    sn = top[top.limb == "limbless"]
    L.append(f"\n**Readout.** At {int(A.ctx.max())} bp of left context the validated core is scored *below* "
             f"GC-matched windows drawn from its own 240 kb locus in {int((top.gap_win < 0).sum())}/{len(top)} "
             f"species (mean Δ = {top.gap_win.mean():+.3f} nats/bp, range "
             f"{top.gap_win.min():+.3f} to {top.gap_win.max():+.3f}), while exceeding its own dinucleotide "
             f"shuffle by only {lim.gap_shuf.mean():+.3f} nats/bp in the four species whose intervals are "
             f"orthologous throughout. A likelihood metric "
             f"that ranks random nearby DNA above a limb-bud-validated enhancer core is not measuring "
             f"regulatory function. The one large core-vs-shuffle margin belongs to the two limbless snakes "
             f"({sn.gap_shuf.min():+.3f} to {sn.gap_shuf.max():+.3f}): shuffling destroys their k-mer "
             f"repetitiveness, which is what the model is actually responding to (Fig. 4).\n")

    L.append("## B. In-silico block mutagenesis: does sensitivity peak on the ETS1 (E1) site?\n")
    L.append("| species | E1 span | blocks | neutral-block Δ (mean ± SD) | E1-block Δ | z | rank (1 = most damaging) |")
    L.append("|---|---|--:|--:|--:|--:|---|")
    for r in B.itertuples():
        span = f"{r.e1_span[0]}–{r.e1_span[1]}" if r.e1_span else "—"
        L.append(f"| {r.species} | {span} | {r.n_blocks} | {f(r.null_mean)} ± {abs(r.null_sd):.4f} | "
                 f"{f(r.e1_mean)} | {f(r.z, 2)} | {r.rank_of_worst}/{r.n_blocks} |")
    zs = B.z.abs().max()
    rk = ", ".join(f"{r.rank_of_worst}/{r.n_blocks}" for r in B.itertuples())
    L.append(f"\n**Readout.** E1 is not a sensitivity peak: every |z| ≤ {zs:.2f} against 20 bp blocks placed "
             f"away from annotated sites, and the E1-containing block ranks {rk} (1 = most damaging) — less "
             f"fragile than a typical block of the same element. In the element whose function is known, "
             f"deleting the block that carries E1 barely moves the likelihood. Note the control on biology, "
             f"not just on the metric: E1 is not individually essential in mouse either (Kvon et al. 2016), so "
             f"a flat profile here is uninformative in both directions.\n")

    L.append("## C0. Where is E1 in each species? Site-placement audit (`data/map_e1.py`)\n")
    L.append("The resurrection construct is only meaningful if the homologous gap can be placed. "
             f"Donor = {spec['donor']} (E1 at core offset {spec['donor_at']}, `{spec['motif']}`). "
             "A confident placement needs a single contiguous run of recipient gaps across the "
             "block *and* an independent landing of the conserved 16 bp 5' flank on the same spot.\n")
    L.append("| species | mode | site (core offset) | gap run /17 | matched /17 | flank anchor | anchor mm /16 | used |")
    L.append("|---|---|--:|--:|--:|--:|--:|---|")
    for sp in ORDER:
        t = T.get(sp)
        if not t:
            continue
        used = ("edit scored" if t.get("reliable") else f"excluded — {t['why']}")
        L.append(f"| {sp} | {t['mode']} | {t['at'] if t['at'] is not None else '—'} | "
                 f"{t['gap_run'] if t['gap_run'] is not None else '—'} | {t['matched']} | "
                 f"{t.get('anchor_at', '—')} | {t.get('anchor_mm', '—')} | {used} |")
    L.append(f"\nThe python gap is unambiguous: 14 of the 17 donor columns are missing as one "
             f"contiguous run, and the anchor lands 2 bp away. *Thamnophis* and *Notechis* fail the "
             f"audit — the retrieved cores are inflated (1,222 bp and 924 bp against 791–818 bp in "
             f"the other species) and *Thamnophis*' core contains a tandem duplication, so the "
             f"aligner parks the block on the wrong copy ~290 bp from the conserved flank. Those "
             f"two constructs were scored and are **excluded from the analysis**; the failure of "
             f"the site to map at all is itself evidence that these particular retrievals are not "
             f"the orthologous element.\n")

    L.append("## C. Snake-to-mouse resurrection, against composition- and position-matched nulls\n")
    L.append("| species | edit | piece | true Δ | z vs site nulls | shuffled piece Δ | z | revcomp Δ | z |")
    L.append("|---|---|---|--:|--:|--:|--:|--:|--:|")
    for r in C.itertuples():
        L.append(f"| {r.species} | {r.edit} @{r.site} | `{r.piece}` | {f(r.true_local)} | {f(r.true_z, 2)} | "
                 f"{f(r.shuf_local)} | {f(r.shuf_z, 2)} | {f(r.rc_local)} | {f(r.rc_z, 2)} |")
    ins = C[C.species == "python_bivittatus"].iloc[0]
    L.append(f"\n**Readout.** The anole E1 17-mer fills a gap that is 14 of the 17 donor alignment columns "
             f"missing in python (vs 15 of 17 present in mouse, 16 of 17 in alligator). Inserting it raises "
             f"the local likelihood of the python element by {ins.true_local:+.4f} nats/bp "
             f"(z={ins.true_z:+.2f} vs {int(ins.n_null)} position-matched insertions of the same 17-mer) — "
             f"but a *dinucleotide-shuffled* copy with identical composition at the same site gives "
             f"{ins.shuf_local:+.4f} (z={ins.shuf_z:+.2f}) and the reverse complement gives "
             f"{ins.rc_local:+.4f} (z={ins.rc_z:+.2f}). The true piece sits "
             f"{(ins.true_local - max(ins.shuf_local, ins.rc_local)) / ins.null_sd:+.2f} null SD behind its "
             f"own controls: the apparent resurrection prices out as 17 bp of the right base composition, "
             f"not as restored regulatory information.\n")
    if C_skipped:
        names = ", ".join(f"*{s['species'].split('_')[0]}* ({s['edit']} @{s['site']})" for s in C_skipped)
        L.append(f"\n**Excluded.** {names} — see the audit above; their site coordinates are not defensible, "
                 f"so their constructs are reported in `results/ctx/edits2.json` but not interpreted.\n")
    dele = C[C["edit"] == "delete"]
    L.append(f"\nDeleting the site from elements where it is intact moves likelihood by "
             f"{', '.join(f'{r.true_local:+.4f} ({r.species.split(chr(95))[0]}, z={r.true_z:+.2f})' for r in dele.itertuples())}. "
             f"Only mouse separates from its own deletion nulls, anolis and alligator do not, so the one "
             f"nominal signal does not replicate across the three species that carry the site.\n")

    txt = "\n".join(L)
    (ROOT / "results" / "controls.md").write_text(txt)
    for name, df in (("A_construct_validity", A), ("B_ism_sensitivity", B), ("C_resurrection", C)):
        df.to_csv(ROOT / "results" / f"controls_{name}.csv", index=False)
    print(txt)
    print(f"wrote results/controls.md + controls_{{A,B,C}}*.csv")


if __name__ == "__main__":
    main()
