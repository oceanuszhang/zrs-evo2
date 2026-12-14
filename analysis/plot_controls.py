"""Figures for the Evo 2 controls — muted, colorblind-safe palette.

Replaces the old blue/amber/red scheme (see results/figures/). Reads the tables written by
analysis/contextual_stats.py plus the per-base locus pass in results/ctx/locus_*.npz.

    .venv/bin/python analysis/plot_controls.py     # -> results/figures/fig*.png

Palette: Okabe-Ito colour-blind-safe hues desaturated for print (teal / sand / rose by limb
state, neutral grey for nulls). Every value that is drawn is also printed in results/controls.md.
"""
import pathlib
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
RES, FIG, CTX = ROOT / "results", ROOT / "results" / "figures", ROOT / "results" / "ctx"
FIG.mkdir(parents=True, exist_ok=True)

# PAPER is the figure canvas and doubles as the knockout colour for marker faces
# and edges, so it must match the page the figure sits on: white, for both the
# LaTeX manuscript and GitHub. GRID is neutralised to suit it.
INK, MUTED, GRID, PAPER = "#232629", "#787b80", "#e0e0e0", "#ffffff"
TEAL, SAND, ROSE, SKY = "#3f7f8c", "#c08b3e", "#a8555f", "#6f93b8"
LIMB_C = {"limbed": TEAL, "vestigial": SAND, "limbless": ROSE}
ORDER = ["mus_musculus", "alligator_mississippiensis", "anolis_carolinensis",
         "python_bivittatus", "thamnophis_sirtalis", "notechis_scutatus"]
SHORT = {"mus_musculus": "mouse", "alligator_mississippiensis": "alligator",
         "anolis_carolinensis": "anole", "python_bivittatus": "python",
         "thamnophis_sirtalis": "garter snake", "notechis_scutatus": "tiger snake"}
MARK = {"mus_musculus": "o", "alligator_mississippiensis": "s",
        "anolis_carolinensis": "^", "python_bivittatus": "D",
        "thamnophis_sirtalis": "v", "notechis_scutatus": "P"}
MINUS = "\u2212"

plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "figure.dpi": 110,
                     "savefig.dpi": 220})

A = pd.read_csv(RES / "controls_A_construct_validity.csv")
B = pd.read_csv(RES / "controls_B_ism_sensitivity.csv")
C = pd.read_csv(RES / "controls_C_resurrection.csv")
K = pd.read_csv(RES / "score_vs_complexity.csv")


_HDR = {}                       # figure -> fraction of height used by the header block


def header(f, title, sub, h_w=(4.0, 9.4), fontsize_sub=7.9):
    """Draw the title + wrapped subtitle at the top and return the fraction of the
    figure height they occupy. Callers pass that to save(), which runs tight_layout
    AFTER all content (including tick labels) exists — doing it earlier, when the axes
    are still empty, is what let subtitles collide with tick labels before.
    """
    h, wid = h_w
    cols = max(20, int(wid * 15.0))
    body = textwrap.fill(sub, cols)
    nlines = body.count("\n") + 1
    pt = 1.0 / (h * 72.0)
    f.text(0.011, 1 - 7 * pt, title, ha="left", va="top", fontsize=11.2,
           fontweight="bold", color=INK)
    f.text(0.011, 1 - 7 * pt - 15 * pt, body, ha="left", va="top", fontsize=fontsize_sub,
           color=MUTED, linespacing=1.35)
    return 7 * pt + 15 * pt + nlines * 11.5 * pt + 16 * pt


def frame(title, sub, ncol=1, w=4.7, h=4.0):
    """Two-panel figure shell; the header block is reserved by header()/save()."""
    f, axes = plt.subplots(1, ncol, figsize=(w * ncol, h), facecolor=PAPER)
    axes = np.atleast_1d(axes)
    for ax in axes:
        ax.set_facecolor(PAPER)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=8.2, length=3)
    _HDR[f] = header(f, title, sub, h_w=(h, w * ncol))
    return f, axes


def lab(ax, x=None, y=None):
    if x:
        ax.set_xlabel(x, fontsize=8.4)
    if y:
        ax.set_ylabel(y, fontsize=8.4)


def _is_categorical(axis):
    """True if this axis is labelled with names rather than numbers."""
    for t in axis.get_ticklabels():
        txt = t.get_text().replace("\u2212", "-").strip()
        if not txt:
            continue
        try:
            float(txt)
        except ValueError:
            return True
    return False


def trim_edge_ticks(ax, frac=0.10):
    """Drop tick values sitting within frac of either limit.

    A tick exactly on an axis edge puts its label half outside the axes, where it hits the
    neighbouring panel's edge label (or the y-axis labels). Trimming is done at draw time,
    after autoscaling, so it does not depend on hand-chosen tick lists.
    """
    for axis in (ax.xaxis, ax.yaxis):
        if _is_categorical(axis):
            # Species rows carry names, not values: dropping an edge tick silently
            # deletes a label and leaves its data row unlabelled. Never trim these.
            continue
        lo, hi = axis.get_view_interval()
        span = hi - lo
        if span <= 0:
            continue
        keep = [float(t) for t in axis.get_ticklocs()
                if lo + frac * span <= t <= hi - frac * span]
        if keep:
            axis.set_ticks(keep)


def finalize(f):
    """Everything that must happen once all content (and tick labels) exist."""
    hdr = _HDR.pop(f, 0.0)
    for ax in f.axes:
        trim_edge_ticks(ax)
    if hdr:
        f.tight_layout(rect=(0, 0, 1, 1 - hdr), w_pad=2.6, h_pad=2.2)


def save(f, name):
    finalize(f)
    f.savefig(FIG / name, bbox_inches="tight", facecolor=PAPER, pad_inches=0.26)
    print("wrote", FIG / name)


# ------------------------------------------------------------------ Fig 1
def fig1():
    top = A[A.ctx == A.ctx.max()].set_index("species").loc[ORDER]
    f, (a1, a2) = frame(
        "Fig. 1  Construct validity: the validated core is not special to the model",
        "Evo 2 7B contextual log-prob. Left: ZRS core vs 20 GC-matched windows spread across its "
        "own 240 kb locus (8 kb context). Right: the same gap at three context lengths.", ncol=2)

    y = np.arange(len(ORDER))[::-1]
    lo, hi = top[["core", "win_mean"]].min().min(), top[["core", "win_mean"]].max().max()
    for i, sp in enumerate(ORDER):
        r, c = top.loc[sp], LIMB_C[top.loc[sp, "limb"]]
        a1.plot([r.win_mean, r.core], [y[i], y[i]], color=GRID, lw=2.4, zorder=1)
        a1.errorbar(r.win_mean, y[i], xerr=r.win_sd, fmt="o", ms=6, color=MUTED, lw=1.0,
                    capsize=2.5, mfc=PAPER, zorder=3)
        a1.scatter(r.core, y[i], s=64, color=c, zorder=4, edgecolor=PAPER, lw=0.9)
        a1.text(r.core - 0.008, y[i], f"{MINUS}{abs(r.gap_win):.3f}", ha="right", va="center",
                fontsize=7.4, color=c, fontweight="bold")
    a1.set_yticks(y, [SHORT[s] for s in ORDER])
    a1.set_xlim(lo - 0.42, hi + 0.03)
    a1.set_xlabel("mean log-prob (nats/bp)")
    a1.set_title("core (filled) vs GC-matched background (open)", fontsize=8.6, pad=7)
    a1.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=v, label=k, markersize=6.5)
                       for k, v in LIMB_C.items()], fontsize=7.2, frameon=False,
              loc="upper center", bbox_to_anchor=(0.5, -0.255), ncol=3,
              title="limb state", title_fontsize=7)

    xs = [0, 1, 2]
    for sp in ORDER:
        d, c = A[A.species == sp].sort_values("ctx"), None
        c = LIMB_C[d.limb.iloc[0]]
        a2.plot(xs, d.gap_win, "-o", color=c, lw=1.6, ms=4.6, label=SHORT[sp])
        a2.fill_between(xs, d.gap_win - d.win_sd / np.sqrt(d.n_win),
                        d.gap_win + d.win_sd / np.sqrt(d.n_win), color=c, alpha=0.12, lw=0)
    a2.axhline(0, color=INK, lw=1.0, ls=":")
    a2.set_xticks(xs, ["0", "1 kb", "8 kb"])
    a2.set_xlabel("left context available")
    a2.set_ylabel(f"core − background (nats/bp)")
    a2.set_title("core below background: 5/6 at 0 ctx, 6/6 at ≥1 kb", fontsize=8.6, pad=7)
    a2.legend(fontsize=7.2, frameon=False, ncol=3, loc="upper center",
              bbox_to_anchor=(0.5, -0.255), columnspacing=1.4, handletextpad=0.5)
    save(f, "fig1_construct_validity.png")
    return f


# ------------------------------------------------------------------ Fig 2
def fig2():
    b = B.sort_values("species", key=lambda s: s.map({k: i for i, k in enumerate(ORDER)}))
    f, (a1, a2) = frame(
        "Fig. 2  Saturation mutagenesis: the E1 ETS block is not a sensitivity peak",
        "Each block of 20 bp permuted in place (composition preserved); effect = local log-prob "
        "change. E1 = the ETS-motif block "
        "inside the 17 bp deleted from every snake examined, whose reintroduction reinstated python "
        "enhancer activity and rescued the knock-in limbs (Kvon et al. 2016). Grey = control blocks "
        "away from the mapped E1 site (mean ± 1 SD, min).", ncol=2)
    y = np.arange(len(b))[::-1]
    for i, r in enumerate(b.itertuples()):
        c = LIMB_C[r.limb]
        a1.axhspan(i - 0.36, i + 0.36, color=GRID, alpha=0.30, lw=0, zorder=0)
        a1.plot(r.null_mean, y[i], "|", ms=22, color=MUTED, zorder=2)
        a1.plot([r.null_mean - r.null_sd, r.null_mean + r.null_sd], [y[i], y[i]],
                color=MUTED, lw=1.6, zorder=2)
        a1.plot(r.null_min, y[i], marker="<", ms=6.5, color=MUTED, zorder=2)
        a1.plot(r.z, y[i], "o", ms=9.5, color=c, zorder=4, mec=PAPER, mew=1.1)
        a1.text(r.z, y[i] + 0.32, f"z={r.z:+.2f}", ha="center", fontsize=7.2, color=c,
                fontweight="bold")
        a2.plot(r.e1_mean, y[i], "o", ms=9.5, color=c, zorder=4, mec=PAPER, mew=1.1)
        a2.plot([r.null_mean - r.null_sd, r.null_mean + r.null_sd], [y[i], y[i]],
                color=MUTED, lw=1.6, zorder=2)
        a2.plot(r.null_mean, y[i], "|", ms=22, color=MUTED, zorder=3)
        a2.text(1.02, y[i], f"rank {int(r.rank_of_worst)}/{int(r.n_blocks)}",
                transform=a2.get_yaxis_transform(), va="center", fontsize=7.2, color=MUTED)
    for ax in (a1, a2):
        ax.axvline(0, color=INK, lw=1.0, ls=":", zorder=1)
        ax.set_yticks(y, [SHORT[s] for s in b.species])
        ax.set_ylim(-0.6, len(b) - 0.2)
    a1.set_xlabel("z of E1-block effect (nats/bp)")
    a1.set_title("E1 vs random 20 bp blocks", fontsize=8.6, pad=7)
    a2.set_xlabel("local log-prob change (nats/bp)")
    a2.set_title("raw effect; rank of 27–28 blocks", fontsize=8.6, pad=7)
    a2.set_xlim(min(b.null_min.min(), b.e1_mean.min()) - 0.012, 0.028)
    save(f, "fig2_ism_e1.png")
    return f


# ------------------------------------------------------------------ Fig 3
def fig3():
    ins, dl = C[C.edit == "insert"], C[C.edit == "delete"]
    f, (a1, a2) = frame(
        "Fig. 3  In-silico resurrection: the anole 17-mer buys python nothing",
        "Left: donor block inserted at the mapped snake gap. Right: block deleted where still "
        "present. Grey bar/line = mean ± 1 SD of 11–12 position-matched control edits; markers "
        "= the true piece, a composition-matched shuffle, and the reverse complement.", ncol=2)

    for i, r in enumerate(ins.itertuples()):
        c = LIMB_C[r.limb]
        a1.axvspan(r.null_mean - r.null_sd, r.null_mean + r.null_sd, color=GRID, alpha=0.4, lw=0,
                   zorder=0)
        a1.plot(r.null_mean, 0, "|", ms=34, color=MUTED, zorder=2)
        a1.annotate("position-matched nulls", (r.null_mean, 0), xytext=(0, -34),
                    textcoords="offset points", ha="center", fontsize=6.6, color=MUTED)
        for dy, nm, val, z, mk, col in [(0.26, "true 17-mer", r.true_local, r.true_z, "o", c),
                                        (0.00, "shuffled", r.shuf_local, r.shuf_z, "s", SKY),
                                        (-0.26, "revcomp", r.rc_local, r.rc_z, "^", MUTED)]:
            a1.plot(val, dy, marker=mk, ms=9, color=col, zorder=4, mec=PAPER, mew=1.1)
            a1.text(val + 0.0012, dy, f"{nm}  z={z:+.2f}", ha="left", va="center",
                    fontsize=6.9, color=col)
    a1.set_yticks([0], [SHORT[s] for s in ins.species])
    a1.set_ylim(-0.55, 0.55)
    a1.axvline(0, color=INK, lw=1.0, ls=":")
    a1.set_xlim(min(r.null_mean - r.null_sd for r in ins.itertuples()) - 0.004,
                max(ins.rc_local.max(), ins.true_local.max()) + 0.011)
    a1.set_xlabel("local log-prob change (nats/bp)")
    a1.set_title("insert at the snake gap", fontsize=8.6, pad=7)

    yy = np.arange(len(dl))[::-1]
    for i, r in enumerate(dl.itertuples()):
        c = LIMB_C[r.limb]
        a2.axvspan(r.null_mean - r.null_sd, r.null_mean + r.null_sd, color=GRID, alpha=0.4, lw=0,
                   zorder=0)
        a2.plot(r.null_mean, yy[i], "|", ms=26, color=MUTED, zorder=2)
        a2.plot(r.true_local, yy[i], "o", ms=9.5, color=c, zorder=4, mec=PAPER, mew=1.1)
        a2.text(r.true_local, yy[i] + 0.3, f"z={r.true_z:+.2f}", ha="center", fontsize=7.2,
                color=c, fontweight="bold")
    a2.axvline(0, color=INK, lw=1.0, ls=":")
    a2.set_yticks(yy, [SHORT[s] for s in dl.species])
    a2.set_ylim(-0.5, len(dl) - 0.1)
    a2.set_xlabel("local log-prob change (nats/bp)")
    a2.set_title("delete the site", fontsize=8.6, pad=7)
    save(f, "fig3_resurrection.png")
    return f


# ------------------------------------------------------------------ Fig 4
def fig4():
    r5 = np.corrcoef(K.rep5, K.score)[0, 1]
    rgc = np.corrcoef(K.gc, K.score)[0, 1]
    f, (a1, a2) = frame(
        "Fig. 4  What the snake 'signal' is: k-mer repetitiveness, not limb status",
        "Core mean log-prob vs fraction of 5-mers seen more than once (left) and vs GC (right). "
        "Marker identifies the species, colour identifies limb state; Pearson r over all 6 species.",
        ncol=2)
    # Six species in a 4.7 in panel cannot be labelled at their points without collisions
    # (mouse/alligator/anole/python cluster within 0.01 nats/bp), so identity is encoded in
    # the marker and read off one shared legend instead of drawn text.
    for ax, xcol, rr in ((a1, "rep5", r5), (a2, "gc", rgc)):
        for d in K.itertuples():
            ax.scatter(getattr(d, xcol), d.score, s=58, marker=MARK[d.species],
                       color=LIMB_C[d.limb], zorder=4, edgecolor=PAPER, lw=0.8)
        sl, ic = np.polyfit(K[xcol], K.score, 1)
        xs = np.linspace(K[xcol].min(), K[xcol].max(), 20)
        ax.plot(xs, sl * xs + ic, color=MUTED, lw=1.2, ls="--", zorder=2)
        ax.set_title(f"Pearson r = {rr:+.3f}", fontsize=8.6, pad=7)
        for col, series in ((0, K[xcol]), (1, K.score)):
            lo, hi = float(series.min()), float(series.max())
            pad = 0.14 * (hi - lo or abs(hi) or 1.0)
            (ax.set_xlim, ax.set_ylim)[col](lo - pad, hi + pad)   # keeps edge ticks off the labels
    a1.set_xlabel("fraction of repeated 5-mers")
    a1.set_ylabel("core mean log-prob (nats/bp)")
    a2.set_xlabel("GC fraction")
    f.legend(handles=[plt.Line2D([], [], marker=MARK[s], ls="", ms=6.5, color=INK,
                                 label=SHORT[s]) for s in ORDER],
             fontsize=6.9, frameon=False, ncol=6, loc="lower center",
             bbox_to_anchor=(0.5, -0.045), columnspacing=1.15, handlelength=1.3)
    save(f, "fig4_complexity_confound.png")
    return f


# ------------------------------------------------------------------ Fig 5
def fig5():
    sps = [p.stem.replace("locus_", "") for p in sorted(CTX.glob("locus_*.npz"))]
    sps.sort(key=ORDER.index)
    f, axes = plt.subplots(len(sps), 1, figsize=(7.0, 1.42 * len(sps)), sharex=True,
                           facecolor=PAPER)
    for ax, sp in zip(np.atleast_1d(axes), sps):
        z = np.load(CTX / f"locus_{sp}.npz")
        cs, cl = int(z["core_start"]), int(z["core_len"])
        # Position 0 of each strand pass has no left context, so its log-prob is undefined
        # (NaN on both strands). It is far outside the plotted window, so start at 1.
        lo, hi = max(1, cs - 42_000), min(len(z["fwd"]), cs + cl + 42_000)
        lp = np.nanmean(np.stack([z["fwd"][lo:hi], z["rc"][lo:hi]]), axis=0)
        idx = np.arange(lo, hi)
        off = (idx - cs) / 1000.0
        sm = pd.Series(lp).rolling(200, center=True, min_periods=1).mean().to_numpy()
        base, sd = float(np.median(sm)), float(np.std(sm))
        c = LIMB_C[A[A.species == sp].limb.iloc[0]]
        ax.axvspan(0, cl / 1000.0, color=c, alpha=0.14, lw=0, zorder=1)
        ax.fill_between(off, base - sd, base + sd, color=MUTED, alpha=0.15, lw=0, zorder=2)
        ax.axhline(base, color=MUTED, lw=0.8, ls=":", zorder=3)
        ax.plot(off, sm, color=c, lw=1.05, zorder=4)
        core = sm[(idx >= cs) & (idx < cs + cl)]
        ax.text(0.998, 0.88, f"{SHORT[sp]}   core {np.nanmean(core):+.4f}   locus {base:+.4f}"
                             f"   gap {np.nanmean(core) - base:+.4f}", transform=ax.transAxes,
                ha="right", fontsize=6.9, color=INK)
        ax.set_ylim(base - 3.0 * sd, base + 3.0 * sd)
        ax.set_yticks([base - sd, base, base + sd],
                      [f"{base - sd:.2f}", f"{base:.2f}", f"{base + sd:.2f}"], fontsize=6.4)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="y", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(labelsize=7, length=3)
        ax.set_facecolor(PAPER)
    np.atleast_1d(axes)[-1].set_xlabel("position relative to ZRS core start (kb)")
    _HDR[f] = header(f, "Fig. 5  Inside the 240 kb locus, the core is ordinary sequence",
                     "200 bp smoothed per-base log-prob (both strands averaged). Shaded = ZRS "
                     "core; dotted line and grey band = locus median +/- 1 SD.",
                     h_w=(1.42 * len(sps), 7.0))
    save(f, "fig5_locus_landscape.png")
    return f


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    fig4()
    fig5()
