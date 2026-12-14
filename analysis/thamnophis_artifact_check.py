"""Where does the "dramatic" snake likelihood actually come from?

The manuscript attributes the elevated Thamnophis mean log-likelihood to one
direct tandem repeat (GGGGAGGGATTATTTT x2). This script tests that claim two
ways:

  1. mask the repeat copies and recompute the mean;
  2. align each snake interval to the python ZRS core and split the per-base
     scores into orthologous vs non-homologous bases, to ask whether the excess
     is a scoring artifact (repetition) or a retrieval artifact (HSP chaining
     dragging in non-orthologous DNA).

    python analysis/thamnophis_artifact_check.py
"""

import csv
import re
from pathlib import Path

from Bio import Align

ROOT = Path(__file__).resolve().parent.parent
SEQ = ROOT / "data" / "sequences"
TOK = ROOT / "results" / "per_token"
MOTIF = "GGGGAGGGATTATTTT"
BASELINE = -1.3863  # -ln(4)
FLANK = 500


def read_fasta(path):
    return "".join(l.strip() for l in path.read_text().splitlines()
                   if not l.startswith(">")).upper()


def per_base(label):
    """Mean of the two strand log-likelihoods at each base of the core FASTA."""
    rows = list(csv.DictReader(open(TOK / f"{label}.csv")))
    out = []
    for r in rows:
        v = [float(r[c]) for c in ("logprob_fwd", "logprob_rc") if r[c] not in ("", None)]
        out.append(sum(v) / len(v) if v else float("nan"))
    return out


def mean(xs):
    xs = [x for x in xs if x == x]
    return sum(xs) / len(xs) if xs else float("nan")


def aligned_cols(query, target):
    """Bases of `target` that align to `query` under a global pairwise alignment."""
    al = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-3,
                               open_gap_score=-8, extend_gap_score=-1)
    aln = al.align(query, target)[0]
    cols = set()
    for (_, pe), (ts, te) in zip(aln.aligned[0], aln.aligned[1]):
        cols.update(range(ts, te))
    return cols


def report(key, query="python_bivittatus"):
    core = read_fasta(SEQ / f"{key}.fasta")
    sc = per_base(key)
    ext = per_base(f"{key}_ext")
    flank = mean(ext[:FLANK] + ext[FLANK + len(core):])
    excess = mean(sc) - BASELINE

    print(f"=== {key}  (orthology reference: {query}) ===")
    print(f"core mean {mean(sc):+.4f} | baseline {BASELINE:+.4f} | own flanks {flank:+.4f} "
          f"| core-flanks {mean(sc) - flank:+.4f}")
    print(f"excess above baseline = {excess:+.4f} nats over {len(core)} bp")

    copies = [m.start() for m in re.finditer("(?=" + MOTIF + ")", core)]
    rep = set()
    for c in copies:
        rep.update(range(c, c + len(MOTIF)))
    masked = mean(x for i, x in enumerate(sc) if i not in rep)
    print(f"1) mask {MOTIF} x{len(copies)} at {copies}: core mean -> {masked:+.4f} "
          f"({masked - mean(sc):+.4f} nats = "
          f"{abs(masked - mean(sc)) / abs(excess):.0%} of the excess)\n" if copies else
          f"1) {MOTIF}: absent")

    orth = aligned_cols(read_fasta(SEQ / f"{query}.fasta"), core)
    a = [x for i, x in enumerate(sc) if i in orth]
    b = [x for i, x in enumerate(sc) if i not in orth]
    print(f"2) split by alignment to {query} core: {len(orth)}/{len(core)} bp "
          f"({len(orth) / len(core):.0%}) orthologous")
    print(f"     orthologous bases       : mean {mean(a):+.4f} (n={len(a)}), "
          f"excess {mean(a) - BASELINE:+.4f}")
    print(f"     non-homologous bases    : mean {mean(b):+.4f} (n={len(b)}), "
          f"excess {mean(b) - BASELINE:+.4f}")
    if excess:
        share = 1 - (len(orth) * (mean(a) - BASELINE)) / (len(core) * excess)
        print(f"     -> {share:.0%} of the interval's total likelihood excess sits in "
              "non-orthologous bases")
    print()


def main():
    for key in ("thamnophis_sirtalis", "notechis_scutatus"):
        report(key)
    print("Reference rows (same statistics, for comparison):")
    for key in ("mus_musculus", "anolis_carolinensis", "python_bivittatus"):
        core = read_fasta(SEQ / f"{key}.fasta")
        sc = per_base(key)
        ext = per_base(f"{key}_ext")
        flank = mean(ext[:FLANK] + ext[FLANK + len(core):])
        print(f"  {key:28s} core {mean(sc):+.4f} | own flanks {flank:+.4f} | "
              f"core-flanks {mean(sc) - flank:+.4f}")


if __name__ == "__main__":
    main()
