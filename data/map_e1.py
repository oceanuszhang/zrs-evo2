"""Map Kvon et al.'s 17-bp ETS1 (E1) site into every species' locus coordinates.

The E1 block is the activity-critical core of the ZRS: it clusters the human limb
malformation point mutations and carries an ETS1 site (Kvon et al. 2016; Simunec et al. 2014). It is intact in the anole and mouse cores, and absent
in the snakes, where the alignment leaves a >=12-column gap flanked by intact sequence. To
score an in-silico resurrection we need that block's position in each species' own locus,
which a BLAST chain does not give: the deletion appears as a gap in a pairwise alignment
against an intact donor, not as an annotated feature.

Method: global pairwise alignment of the anolis core (donor; it carries the exact 17-mer
CAAGGAAGTTACCTCAG) against each recipient core, with the same scoring as
analysis/thamnophis_artifact_check.py. The donor's 17 alignment columns are projected
onto each recipient: the longest run of gaps on the recipient side locates the deletion
(insertion point for the resurrection construct); aligned mismatch columns locate the
homologous block for the deletion-direction constructs.

    python data/map_e1.py            # writes data/e1_site.json
"""

import json
import sys
from pathlib import Path

from Bio import Align

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R.parent))

E1_17 = "CAAGGAAGTTACCTCAG"          # intact in the anole donor (verified by exact search)
BLOCK = len(E1_17)
RECIPIENTS = ["python_bivittatus", "mus_musculus", "alligator_mississippiensis",
              "thamnophis_sirtalis", "notechis_scutatus"]


def aligner():
    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -8, -1
    al.end_gap_score = 0.0            # free terminal gaps (Bio >= 1.84 name)
    return al


def columns(donor, recip):
    """aligned strings plus, per column, the donor/recipient base index (-1 = gap)."""
    aln = aligner().align(donor, recip)[0]
    td, tr = str(aln[0]), str(aln[1])
    start = next((i for i in range(len(td)) if td[i] != "-" and tr[i] != "-"), 0)
    td, tr = td[start:], tr[start:]
    id_, ir, cd, cr = -1, -1, [], []
    for x, y in zip(td, tr):
        id_ += 1 if x != "-" else 0
        ir += 1 if y != "-" else 0
        cd.append(id_ if x != "-" else -1)
        cr.append(ir if y != "-" else -1)
    return cd, cr


def anchor_point(recip, donor, at, win=16, max_mm=6):
    """Insertion point from the donor's 16 bp 5' flank of E1 (`TACCTAATTAATTAAG`).

    Used for the deleted-site (insert-mode) recipients: a global alignment can park a
    duplicated recipient (thamnophis' core carries a tandem duplication) on the wrong
    copy, putting the gap hundreds of bp from the real one. An 8 bp flank is not
    discriminative -- it ties between the true site and a lookalike `TAATGAAG` 500 bp
    away -- so score 16 bp and require the best cluster to stand alone.

    Returns (position, mismatches, anchor, n_clusters).
    """
    anch = donor[at - win:at]
    hits = sorted(i for i in range(len(recip) - win + 1)
                  if sum(x != y for x, y in zip(recip[i:i + win], anch)) <= max_mm)
    if not hits:
        return None, None, anch, 0
    clusters, cur = [], [hits[0]]
    for i in hits[1:]:                       # merge hits within 25 bp into one locus
        (cur.append(i) if i - cur[-1] <= 25 else (clusters.append(cur), cur.clear() or cur.append(i)))
    clusters.append(cur)
    scored = [(min(sum(x != y for x, y in zip(recip[i:i + win], anch)) for i in c), c[0]) for c in clusters]
    scored.sort()
    return scored[0][1] + win, scored[0][0], anch, len(scored)


def project(donor, recip, at, length):
    """where do donor columns [at, at+length) land in the recipient?

    `insert_at` is the recipient coordinate the donor block would occupy if it were
    present: the base immediately after the last column aligned before the longest run
    of recipient gaps inside the block. Using r_lo (first aligned base in the block) is
    wrong when a handful of scattered columns still match -- on a recipient whose core is
    inflated by a tandem duplication (thamnophis) those stray matches sit hundreds of bp
    away from the real deletion point.
    """
    cd, cr = columns(donor, recip)
    cols = [i for i in range(len(cd)) if cd[i] != -1 and at <= cd[i] < at + length]
    partners = [cr[i] for i in cols]
    inside = [p for p in partners if p != -1]
    # longest gap run within the block, and the recipient base that precedes it
    best = (0, None, None)                       # (run length, recip before, recip after)
    run, prev = 0, None
    for i in cols:
        if cr[i] == -1:
            run += 1
            if run > best[0]:
                best = (run, prev, next((cr[j] for j in cols[cols.index(i) + 1:] if cr[j] != -1), None))
        else:
            prev, run = cr[i], 0
    return dict(columns=len(cols), matched=len(inside), gaps=len(partners) - len(inside),
                r_lo=min(inside) if inside else None,
                r_hi=max(inside) + 1 if inside else None,
                gap_run=best[0], insert_at=(best[1] + 1) if best[1] is not None else best[2])


def main():
    from analysis.seqops import loci

    L = loci()
    donor = "anolis_carolinensis"
    dcore = L[donor]["core"]
    d_at = dcore.find(E1_17)
    if d_at < 0:
        raise SystemExit(f"E1 17-mer not present in {donor} core — check retrieval")
    print(f"donor {donor}: E1 at core offset {d_at} "
          f"(locus {L[donor]['core_start'] + d_at}), motif {E1_17}")

    targets = []
    for key in RECIPIENTS:
        p = project(dcore, L[key]["core"], d_at, BLOCK)
        # mode: a real deletion in the recipient shows as >=12 gapped columns of 17
        if p["gaps"] >= 12 or p["columns"] == 0:
            p["mode"] = "insert"
            p["len"] = BLOCK
            p["at"] = p["insert_at"]
            p["at_source"] = "alignment gap run"
            a_at, a_mm, a_seq, a_n = anchor_point(L[key]["core"], dcore, d_at)
            p["anchor_at"], p["anchor_mm"], p["anchor_flank"], p["anchor_clusters"] = a_at, a_mm, a_seq, a_n
            # a real deletion aligns as ONE contiguous run of recipient gaps, and the
            # conserved 5' flank of E1 independently lands on the same spot. Scattered
            # matches or a flank hundreds of bp away mean the placement is not trustworthy
            # (thamnophis' core is inflated by a tandem duplication, so the aligner parks
            # the block on the wrong copy). Such sites are mapped but never edited.
            run_ok = p["gap_run"] >= 12
            anch_ok = (a_at is not None and p["at"] is not None and abs(a_at - p["at"]) <= 25
                       and a_mm is not None and a_mm <= 4)
            p["reliable"] = bool(run_ok and anch_ok)
            p["why"] = ("ok" if p["reliable"] else
                        f"gap_run={p['gap_run']}/17, anchor {a_at} vs site {p['at']} "
                        f"({a_mm}/16 mismatches, {a_n} clusters)")
        else:
            p["mode"] = "delete"
            p["at"] = p["r_lo"]
            p["len"] = (p["r_hi"] - p["r_lo"]) if p["r_lo"] is not None else 0
            p["at_source"] = "alignment"
            p["reliable"] = bool(p["matched"] >= 10)
            p["why"] = "ok" if p["reliable"] else f"only {p['matched']}/17 columns aligned"
        p["species"] = key
        p["locus_at"] = (L[key]["core_start"] + p["at"]) if p["at"] is not None else None
        ctx = L[key]["core"]
        flank = "" if p["at"] is None else ctx[max(0, p["at"] - 12):p["at"] + 12]
        tag = "" if p["mode"] != "insert" else \
            f" (anchor at {p['anchor_at']}, {p['anchor_mm']} mm, {p['anchor_clusters']} cluster(s))"
        flag = "" if p["reliable"] else f"  UNRELIABLE: {p['why']}"
        print(f"  {key:28s} cols={p['columns']:2d} matched={p['matched']:2d} gaps={p['gaps']:2d} "
              f"gap_run={p['gap_run']:2d} recip=[{p['r_lo']},{p['r_hi']}] -> {p['mode']} "
              f"len={p['len']} at={p['at']} via {p['at_source']}{tag}  context ...{flank}...{flag}")
        targets.append(p)

    out = {"donor": donor, "motif": E1_17, "donor_at": d_at, "donor_len": BLOCK,
           "donor_locus_at": L[donor]["core_start"] + d_at,
           "donor_core_start": L[donor]["core_start"], "donor_core_len": L[donor]["core_len"],
           "targets": targets}
    (R / "e1_site.json").write_text(json.dumps(out, indent=1))
    print("wrote data/e1_site.json")


if __name__ == "__main__":
    main()
