"""Figure: Evo 2 mean log-likelihood of the ZRS core, by species ordered by limb loss.

    python analysis/plot_scores.py   # reads results/zrs_scores.csv -> results/zrs_figure.png

Note on the Kvon et al. 2016 annotation: that study scored ZRS activity from lacZ
staining patterns in transgenic mice and reported NO quantitative activity
threshold, so no horizontal cutoff line can be drawn honestly on a log-likelihood
axis. What is annotated instead is the phylogenetic boundary they established --
ZRS orthologs up to and including boa drove normal ZPA activity; python drove
almost none and king cobra none at all.
"""

import math
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
SCORES = ROOT / "results" / "zrs_scores.csv"
OUT = ROOT / "results" / "zrs_figure.png"

# Validated categorical slots 1/4/8 (see dataviz references/palette.md).
COLORS = {"limbed": "#2a78d6", "vestigial": "#eda100", "limbless": "#e34948"}
INK, MUTED = "#0b0b0b", "#52514e"


def limb_class(status):
    s = status.lower()
    return "vestigial" if "vestigial" in s else ("limbless" if "limbless" in s else "limbed")


def main():
    df = pd.read_csv(SCORES)
    df = df[df.region == "core"].sort_values("order")
    df["klass"] = df.limb_status.map(limb_class)
    labels = [f"{r.species.split()[0]}\n" + textwrap.fill(r.common_name, 14)
              for r in df.itertuples()]

    fig, ax = plt.subplots(figsize=(9.0, 5.4))
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")
    x = range(len(df))
    bars = ax.bar(x, df.mean_log_likelihood, width=0.62,
                  color=[COLORS[k] for k in df.klass], zorder=3)

    # Direct value labels: required relief for the yellow slot's sub-3:1 contrast.
    # A uniform guess over {A,C,G,T} scores -ln(4). It is the only defensible
    # reference line here: it shows how little signal the model extracts at all.
    chance = -math.log(4)
    ax.set_ylim(chance * 1.10, 0)
    ax.axhline(chance, color=MUTED, lw=1.2, ls=(0, (5, 3)), zorder=4)
    ax.annotate(f"uniform A/C/G/T baseline ({chance:.3f})", (len(df) - 0.45, chance),
                textcoords="offset points", xytext=(0, 5), ha="right", va="bottom",
                fontsize=8.5, color=MUTED, zorder=5)
    for b, v in zip(bars, df.mean_log_likelihood):
        ax.annotate(f"{v:.3f}", (b.get_x() + b.get_width() / 2, v), textcoords="offset points",
                    xytext=(0, -11), ha="center", va="top", fontsize=9, color=INK, zorder=4)

    # Phylogenetic boundary from Kvon et al. 2016 (not a y-axis threshold).
    snake_idx = [i for i, k in enumerate(df.klass) if k != "limbed"]
    if snake_idx:
        edge = min(snake_idx) - 0.5
        ax.axvline(edge, color=MUTED, lw=1, ls=(0, (4, 3)), zorder=2)
        ax.annotate("Kvon et al. 2016: ZRS drove normal ZPA activity\nup to boa; "
                    "near-zero in python, zero in king cobra",
                    (edge + 0.1, 0.97), xycoords=("data", "axes fraction"),
                    va="top", ha="left", fontsize=8.5, color=MUTED, zorder=5,
                    bbox=dict(boxstyle="round,pad=0.4", fc="#ffffff", ec="none", alpha=0.88))

    ax.set_xticks(list(x))
    ax.set_xticklabels(labels, fontsize=8.5, color=INK, linespacing=1.3)
    ax.set_ylabel("Evo 2 mean log-likelihood per base (nats)", fontsize=10, color=INK)
    ax.set_title("ZRS sequence likelihood across the squamate limb-loss gradient",
                 fontsize=12.5, color=INK, pad=14, loc="left")
    ax.annotate(f"{df.model.iloc[0]}, ZRS core only, mean of both strands; "
                "species ordered most- to least-limbed",
                (0, 1.015), xycoords="axes fraction", fontsize=8.5, color=MUTED)
    ax.grid(axis="y", color="#e0e0e0", lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#d6d5d1")
    ax.tick_params(colors=MUTED, length=0)

    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[k]) for k in COLORS]
    ax.legend(handles, [k.capitalize() for k in COLORS], frameon=False, fontsize=9,
              loc="lower left", ncol=3, bbox_to_anchor=(0, -0.26), labelcolor=MUTED)

    fig.tight_layout()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=200, facecolor=fig.get_facecolor())
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
