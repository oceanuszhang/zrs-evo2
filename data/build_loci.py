"""Build the genomic loci used for in-context scoring (v2 of the pilot).

The v1 pilot scored each ZRS core in isolation (0.8-2.2 kb) and the metric failed
its within-species control. This script builds the input for the corrected design:
each species' ZRS core embedded in +/- CTX bp of its own genomic sequence, oriented
as the mouse ZRS so that cores and control windows are comparable within a species.

    NCBI_EMAIL=you@example.org python data/build_loci.py

Writes data/loci/<key>.fasta and data/loci/loci.json. Raw NCBI responses are cached
under data/raw/ (gitignored) and reused, so re-running is offline unless the window
changes.
"""

import json
from pathlib import Path

import pandas as pd

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_zrs import fetch_region, write_fasta  # noqa: E402
from Bio.Seq import Seq  # noqa: E402

SEQ_DIR = Path(__file__).resolve().parent / "sequences"
LOCUS_DIR = Path(__file__).resolve().parent / "loci"
CTX = 120_000          # bp of genomic context on each side of the core
RECORD_MAX = 250_000_000  # clip: some records are chromosome-scale


def main(ctx=CTX):
    man = pd.read_csv(SEQ_DIR / "manifest.tsv", sep="\t")
    LOCUS_DIR.mkdir(exist_ok=True)
    out = {}
    for _, r in man[man.status == "ok"].iterrows():
        key, acc = r["key"], r["accession"]
        start, end = int(r["start"]), int(r["end"])          # 1-based, core span
        lo = max(1, start - ctx)
        hi = min(end + ctx, RECORD_MAX)
        locus = fetch_region(acc, lo, hi)                     # plus strand of the record
        if r["strand"] == "-":                                # orient like the mouse ZRS
            locus = str(Seq(locus).reverse_complement())
            offset = hi - end                                 # core start in locus coords
        else:
            offset = start - lo
        core = "".join((SEQ_DIR / f"{key}.fasta").read_text().split("\n")[1:]).strip().upper()
        assert locus[offset:offset + len(core)] == core, f"core/locus mismatch: {key}"
        write_fasta(LOCUS_DIR / f"{key}.fasta",
                    f"{key} {r['species']} {acc}:{lo}-{hi}({r['strand']}) locus oriented as mouse ZRS",
                    locus)
        gc = (locus.count("G") + locus.count("C")) / len(locus)
        out[key] = dict(species=r["species"], accession=acc, locus_start=lo, locus_end=hi,
                        genomic_strand=r["strand"], locus_len=len(locus), core_start=offset,
                        core_len=len(core), locus_gc=round(gc, 4),
                        left_context=offset, right_context=len(locus) - offset - len(core))
        print(f"{key:28s} locus {len(locus):,} bp  core@{offset:,}+{len(core)}  "
              f"L/R ctx {out[key]['left_context']:,}/{out[key]['right_context']:,}  GC {gc:.3f}")
    (LOCUS_DIR / "loci.json").write_text(json.dumps(out, indent=1))
    print(f"\nwrote {len(out)} loci + {LOCUS_DIR / 'loci.json'}")


if __name__ == "__main__":
    main()
