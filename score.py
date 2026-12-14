"""Turn Modal's raw Evo 2 output into results/zrs_scores.csv.

    modal run modal_app.py        # writes results/evo2_raw_scores.json
    python score.py               # writes results/zrs_scores.csv + per_token/*.csv

Per-token scores are written one CSV per sequence so the lowest-scoring positions
can later be compared with the TF motifs reported by Kvon et al. 2016.
"""

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "results" / "evo2_raw_scores.json"
MANIFEST = ROOT / "data" / "sequences" / "manifest.tsv"
OUT = ROOT / "results" / "zrs_scores.csv"
PER_TOKEN = ROOT / "results" / "per_token"


def main():
    raw = json.loads(RAW.read_text())
    manifest = pd.read_csv(MANIFEST, sep="\t")
    meta = manifest.set_index("key").to_dict("index")

    PER_TOKEN.mkdir(parents=True, exist_ok=True)
    rows = []
    for r in raw["results"]:
        label = r["label"]
        key = label[:-4] if label.endswith("_ext") else label
        m = meta.get(key, {})
        rows.append(dict(
            species=m.get("species", key), common_name=m.get("common_name", ""),
            limb_status=m.get("limb_status", ""), label=label,
            mean_log_likelihood=r["mean_log_likelihood"],
            mean_ll_fwd=r.get("mean_ll_fwd"), mean_ll_rc=r.get("mean_ll_rc"),
            length=r["length"], region="ext" if label.endswith("_ext") else "core",
            key=key, order=m.get("order"), model=raw["model"],
            identity_to_query=m.get("identity"), core_cov=m.get("core_cov"),
            accession=m.get("accession"), start=m.get("start"), end=m.get("end"),
            strand=m.get("strand"), kvon2016=m.get("kvon2016"),
        ))
        pd.DataFrame(dict(position=range(1, r["length"] + 1),
                          logprob_fwd=r["per_token_fwd"],
                          logprob_rc=r.get("per_token_rc", [None] * r["length"]))
                     ).to_csv(PER_TOKEN / f"{label}.csv", index=False)

    df = pd.DataFrame(rows).sort_values(["region", "order"], na_position="last")
    df.to_csv(OUT, index=False)
    print(df[["species", "label", "region", "length", "mean_log_likelihood"]].to_string(index=False))
    print(f"\nwrote {OUT} and {len(rows)} per-token CSVs to {PER_TOKEN}")


if __name__ == "__main__":
    main()
