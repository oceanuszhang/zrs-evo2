"""Per-base locus landscape: how ordinary is the core? (feeds Fig. 5 + Results text)"""
import numpy as np, pandas as pd, pathlib
ROOT = pathlib.Path(__file__).resolve().parents[1]
CTX = ROOT / "results" / "ctx"
rows = []
for p in sorted(CTX.glob("locus_*.npz")):
    sp = p.stem.replace("locus_", "")
    z = np.load(p)
    lp = np.nanmean(np.stack([z["fwd"], z["rc"]]), axis=0)
    cs, cl = int(z["core_start"]), int(z["core_len"])
    nan = int(np.isnan(lp).sum())
    # 200 bp non-overlapping window means over the whole locus
    w = 200
    n = len(lp) // w * w
    win = lp[:n].reshape(-1, w).mean(axis=1)
    core = np.nanmean(lp[cs:cs + cl])
    pct = float((win < core).mean() * 100)
    # rank of the window containing the core
    wi = cs // w
    order = np.argsort(-np.nan_to_num(win, nan=-9))
    rank = int(np.where(order == wi)[0][0]) + 1 if wi < len(win) else -1
    rows.append(dict(species=sp, locus=len(lp), core_len=cl, nan=nan,
                     core_mean=round(float(core), 4), locus_mean=round(float(np.nanmean(lp)), 4),
                     locus_sd=round(float(np.nanstd(win)), 4), core_pct_within_locus=round(pct, 1),
                     core_window_rank=f"{rank}/{len(win)}",
                     z_in_windows=round(float((core - np.nanmean(win)) / np.nanstd(win)), 2)))
df = pd.DataFrame(rows)
print(df.to_string(index=False))
df.to_csv(ROOT / "results" / "locus_landscape.csv", index=False)
print("\nwrote results/locus_landscape.csv")
