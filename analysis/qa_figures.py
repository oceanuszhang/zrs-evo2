# Figure layout QA: fail if any two drawn text objects overlap.
#
# Every figure in plot_controls.py is regenerated here with save() replaced by a
# collision check, so layout regressions (labels drifting onto tick numbers,
# subtitles eating panel titles) are caught without eyeballing PNGs. Bboxes come
# from the real Agg renderer after finalize(), i.e. exactly what the PNG shows.
#
#   .venv/bin/python analysis/qa_figures.py        # exit 1 on any overlap
import itertools
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import plot_controls as pc  # noqa: E402

Bbox = matplotlib.transforms.Bbox
MIN_OVERLAP_PX = 2.0        # sub-2 px touches are antialiasing, not a layout bug


def collect(f):
    """(owner, text, display bbox) for every string the figure draws."""
    f.canvas.draw()
    r = f.canvas.get_renderer()
    items = []
    for k, ax in enumerate(f.axes):
        for t in list(ax.texts) + [ax.title, ax.xaxis.label, ax.yaxis.label]:
            if t.get_text().strip():
                items.append((f"ax{k}", t.get_text().replace("\n", " ")[:32],
                              t.get_window_extent(r)))
        for tick in list(ax.get_xticklabels()) + list(ax.get_yticklabels()):
            if tick.get_text().strip():
                items.append((f"ax{k}.tick", tick.get_text()[:32], tick.get_window_extent(r)))
        lg = ax.get_legend()
        if lg is not None:
            # get_title() too: a legend title is drawn text like any other and has
            # collided with an axis label here before.
            for t in list(lg.get_texts()) + [lg.get_title()]:
                if t.get_text().strip():
                    items.append((f"ax{k}.legend", t.get_text()[:32], t.get_window_extent(r)))
    for t in f.texts:
        items.append(("figure", t.get_text().replace("\n", " ")[:32], t.get_window_extent(r)))
    for lg in f.legends:
        for t in list(lg.get_texts()) + [lg.get_title()]:
            if t.get_text().strip():
                items.append(("figure.legend", t.get_text()[:32], t.get_window_extent(r)))
    return items


def check(f, name):
    pc.finalize(f)
    items = collect(f)
    bad = []
    for (w1, t1, b1), (w2, t2, b2) in itertools.combinations(items, 2):
        ov = Bbox.intersection(b1, b2)
        if ov is not None and ov.width > MIN_OVERLAP_PX and ov.height > MIN_OVERLAP_PX:
            bad.append((w1, t1, w2, t2, round(ov.width, 1), round(ov.height, 1)))

    # Header clearance: the figure title/subtitle must stay above every axes rectangle
    # in the same pixel space the PNG is drawn in (legends live below, so exclude them).
    # No "inside the canvas" test: savefig uses bbox_inches="tight", whose crop box is
    # derived from these very bboxes, so such a test would be true by construction.
    f.canvas.draw()
    rend = f.canvas.get_renderer()
    hdr = [b for owner, _t, b in items if owner == "figure"]
    tops = [ax.get_window_extent(rend).y1 for ax in f.axes]
    if hdr and tops:
        sub_bot = min(b.y0 for b in hdr)
        if sub_bot < max(tops) + MIN_OVERLAP_PX:
            bad.append(("figure", "header_below_axes_top", round(sub_bot, 1),
                        round(max(tops), 1)))
    print(f"{name:34s} {len(items):3d} texts  {len(bad)} overlaps")
    for b in bad:
        print("    OVERLAP", b)
    return len(bad)


def main():
    def _no_write(f, name):
        pass

    pc.save = _no_write                 # layout check only; PNGs come from plot_controls.py
    total = 0
    for fn in (pc.fig1, pc.fig2, pc.fig3, pc.fig4, pc.fig5):
        total += check(fn(), fn.__name__)
    print("TOTAL overlaps:", total)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
