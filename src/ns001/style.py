"""Shared figure style for NS001, following the Nature research figure guide
(research-figure-guide.nature.com: "Preparing figures – our specifications" and
"Building and exporting figure panels"). Change the rules here and rerun the notebook
(or scripts/make_figures_and_tables.py). No statistics depend on this file.

Rules
  * Size: drawn at the printed size. Width 89 mm (single column), 183 mm (double column) or
    in between when the content needs it; height at most 170 mm.
  * Font: Arial or Helvetica (Liberation Sans, metrically identical, where neither is
    installed). Text 5-7 pt: labels 7 pt, ticks 6 pt, dense labels 5.5 pt. Panel letters
    8 pt, bold, lower case (a, b, c), aligned at the top left of each panel.
  * Text is black or grey, never coloured; colour is carried by the data marks and keys.
  * Axes: white background, thin black left and bottom axes (0.5 pt), outward ticks, no grid,
    no shading, no frames around legends.
  * Colour: the Okabe-Ito palette recommended by the guide. Condition colours (WT green,
    A blue, B gold) mark conditions only. Background data are light grey. Standardised
    intensities use a purple-white-red diverging scale, which avoids the condition hues;
    missing measurements are hatched grey, distinct from every value on that scale.
  * Markers: filled = measured or well quantified; open = few measurements.
  * Reference lines (thresholds, zero, identity): thin, grey, dashed.
  * One compact legend per figure, underneath it.
  * Export: PDF and EPS (fonts embedded as TrueType 42, text editable), SVG (text as text)
    and 600 dpi PNG.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np

OKABE_ITO = {
    "black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
    "yellow": "#F0E442", "blue": "#0072B2", "vermillion": "#D55E00",
    "purple": "#CC79A7",
}

# The colour of each condition, used in every figure and in the comparison page.
CONDITION_ORDER = ("WT", "A", "B")
CONDITION_COLOURS = {"WT": OKABE_ITO["green"], "A": OKABE_ITO["blue"], "B": OKABE_ITO["orange"]}

MM = 1 / 25.4
SINGLE_COLUMN = 89 * MM        # inches
DOUBLE_COLUMN = 183 * MM
MAX_HEIGHT = 170 * MM

FONT = 7.0                     # axis labels, titles, legends
TICK_FONT = 6.0
SMALL_FONT = 5.5               # dense labels (run identifiers, protein names)
LETTER_FONT = 8.0
LINE = 0.5                     # axes, ticks, whiskers
REF_LINE = 0.4                 # reference lines

BACKGROUND_GREY = "#C8C8C8"    # not-significant / background points
REF_GREY = "#8C8C8C"           # reference lines
NOTE_GREY = "#595959"          # secondary text
MISSING_GREY = "#D9D9D9"       # missing measurement (with hatching)
REF_DASH = (0, (3, 2))

POINT = 12                     # scatter marker area (pt²) for data points
POINT_SMALL = 2                # background points
RUN_GAP = 1.0                  # gap between the WT, A and B blocks on run axes, in run widths

# Figure 5: one diverging family, slate indigo (below / negative) - warm white - terracotta
# (above); hues kept away from the condition colours. Row z-scores of measured intensity (Figure 5a).
ZSCORE_MAP = mcolors.LinearSegmentedColormap.from_list(
    "zscore", ["#5F6399", "#ABAED3", "#F7F6F3", "#E8B5A8", "#BC6152"])
# Fold changes (Figure 5b): muted lavender (negative) - white - eucalyptus (positive), distinct
# from the z-score palette of panel a.
FOLD_CHANGE_MAP = mcolors.LinearSegmentedColormap.from_list(
    "fold_change", ["#65558D", "#9D91BC", "#D2CBE3", "#F7F7F7", "#C4DBD3", "#82B0A1", "#387B68"])
# Differences between runs: light to dark blue-grey (sequential).
SEQUENTIAL_MAP = mcolors.LinearSegmentedColormap.from_list(
    "runs", ["#F4F6F8", "#9DB4C8", "#3C5A75", "#13263A"])


def use_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "Nimbus Sans", "DejaVu Sans"],
        "mathtext.default": "regular",
        "font.size": FONT, "axes.labelsize": FONT, "axes.titlesize": FONT,
        "xtick.labelsize": TICK_FONT, "ytick.labelsize": TICK_FONT, "legend.fontsize": FONT,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#000000", "axes.labelcolor": "#000000", "text.color": "#000000",
        "xtick.color": "#000000", "ytick.color": "#000000",
        "axes.linewidth": LINE, "xtick.major.width": LINE, "ytick.major.width": LINE,
        "xtick.major.size": 2.0, "ytick.major.size": 2.0, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "axes.labelpad": 2, "axes.titlepad": 3, "axes.titleweight": "normal",
        "axes.grid": False, "legend.frameon": False, "legend.handletextpad": 0.3,
        "legend.columnspacing": 1.2, "legend.borderaxespad": 0.2, "legend.handleheight": 0.6,
        "lines.linewidth": 0.8, "patch.linewidth": LINE, "hatch.linewidth": 0.4,
        "boxplot.flierprops.markersize": 1.5,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "figure.dpi": 150, "savefig.dpi": 600, "savefig.facecolor": "white",
        "figure.constrained_layout.use": True,
        "figure.constrained_layout.h_pad": 0.03, "figure.constrained_layout.w_pad": 0.03,
        "figure.constrained_layout.hspace": 0.04, "figure.constrained_layout.wspace": 0.04,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


EXPORT_FORMATS = ("pdf", "svg", "eps", "png")


def save(fig, name, directory, formats=EXPORT_FORMATS):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for ext in formats:
        fig.savefig(directory / f"{name}.{ext}")
    return [directory / f"{name}.{ext}" for ext in formats]


def condition_handles(conditions=CONDITION_ORDER, label="{}", filled=True, marker="o"):
    return [plt.Line2D([], [], marker=marker, ls="", ms=3.6, mfc=CONDITION_COLOURS[c] if filled else "white",
                       mec=CONDITION_COLOURS[c] if not filled else "white", mew=0.3 if filled else 0.8,
                       label=label.format(c)) for c in conditions]


def legend_below(fig, handles, ncol=None, **kw):
    """One compact legend centred under the figure."""
    return fig.legend(handles=handles, loc="outside lower center", ncol=ncol or len(handles),
                      handlelength=1.2, borderaxespad=0.1, **kw)


def ref_line(ax, value, axis="h", **kw):
    f = ax.axhline if axis == "h" else ax.axvline
    return f(value, color=REF_GREY, lw=REF_LINE, ls=REF_DASH, zorder=1, **kw)


def finish(fig, letters):
    """Fix the layout, then put bold panel letters at the top left of each panel, aligned
    with the left edge of the panel's y-axis label. `letters`: [(axis, letter), ...]."""
    for ax, _ in letters:        # reserve a line above untitled panels for the letter
        if not ax.get_title() and not ax.get_title(loc="left"):
            ax.set_title(" ", fontsize=LETTER_FONT)
    fig.canvas.draw()
    fig.set_layout_engine("none")
    renderer = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    out = []
    for ax, letter in letters:
        x0 = inv.transform((ax.get_tightbbox(renderer).x0, 0))[0]
        titles = [t for t in (ax.title, ax._left_title) if t.get_text().strip()]
        if titles:               # a real title: the letter goes level with its first line
            y = inv.transform((0, max(t.get_window_extent(renderer).y1 for t in titles)))[1]
            out.append(fig.text(x0, y, letter, fontsize=LETTER_FONT, fontweight="bold", ha="left", va="top"))
        else:                    # clear of the top tick label
            y = ax.get_position().y1 + TICK_FONT / 2 / 72 / fig.get_figheight()
            out.append(fig.text(x0, y + 0.004, letter, fontsize=LETTER_FONT, fontweight="bold",
                                ha="left", va="bottom"))
    return out


def run_axis(samples, condition_of, gap=RUN_GAP):
    """x positions for runs grouped by condition, with a gap between conditions."""
    pos, x, prev = [], 0.0, None
    for s in samples:
        if prev is not None and condition_of[s] != prev:
            x += gap
        pos.append(x); x += 1; prev = condition_of[s]
    return np.array(pos)


def run_ticks(ax, pos, samples, run_of, condition_of=None, fontsize=SMALL_FONT):
    """Run identifiers under the axis, in black (the data marks carry the condition colour)."""
    ax.set_xticks(pos, [run_of[s] for s in samples], rotation=90, fontsize=fontsize)


def missing_patch(label="Not measured"):
    return plt.Rectangle((0, 0), 1, 1, facecolor=MISSING_GREY, edgecolor="#9A9A9A", hatch="//////",
                         lw=0, label=label)


def _nearest_is_own(box, own, pts):
    """True when the point closest to the label's nearest edge is the label's own point."""
    def gap(p):
        return np.hypot(max(box.x0 - p[0], 0, p[0] - box.x1), max(box.y0 - p[1], 0, p[1] - box.y1))
    g = gap(own)
    return all(gap(p) > g + 1.0 for p in pts if not np.allclose(p, own))


def place_tags(ax, items, fontsize=SMALL_FONT, avoid_xy=(), color="#000000"):
    """Short labels next to points (e.g. run identifiers). Tries eight directions at
    increasing distance and keeps the first position whose text touches no other label,
    no point and no panel edge; labels moved away from their point get a thin leader line."""
    fig = ax.figure
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    box_ax = ax.get_window_extent(r)
    pts = np.array([ax.transData.transform(p) for p in avoid_xy]) if len(avoid_xy) else np.zeros((0, 2))
    directions = [(1, 0.6, "left", "bottom"), (-1, 0.6, "right", "bottom"), (1, -0.6, "left", "top"),
                  (-1, -0.6, "right", "top"), (0, 1, "center", "bottom"), (0, -1, "center", "top"),
                  (1, 0, "left", "center"), (-1, 0, "right", "center")]
    placed, out = [], []
    # most crowded points first, so they get the closest free positions
    order = sorted(range(len(items)), key=lambda k: -sum(
        np.hypot(*(ax.transData.transform(items[k][:2]) - p)) < 25 for p in pts))
    chosen = {}
    for k in order:
        x, y, text = items[k]
        own = ax.transData.transform((x, y))
        res = None
        for dist in (3, 5, 8, 11, 15, 20):
            for ux, uy, ha, va in directions:
                t = ax.annotate(text, (x, y), xytext=(ux * dist, uy * dist), textcoords="offset points",
                                ha=ha, va=va, fontsize=fontsize, color=color, zorder=6)
                t.set_in_layout(False)
                b = t.get_window_extent(r).padded(0.8)
                t.remove()
                ok = (b.x0 > box_ax.x0 + 1 and b.x1 < box_ax.x1 - 1 and b.y0 > box_ax.y0 + 1
                      and b.y1 < box_ax.y1 - 1 and not any(b.overlaps(o) for o in placed)
                      and not any(b.x0 - 1.5 <= px <= b.x1 + 1.5 and b.y0 - 1.5 <= py <= b.y1 + 1.5 for px, py in pts)
                      and (dist > 5 or _nearest_is_own(b, own, pts)))
                if ok:
                    res = (ux * dist, uy * dist, ha, va, dist, b); break
            if res:
                break
        if res is None:
            raise RuntimeError(f"no free position for the tag {text!r}")
        placed.append(res[5]); chosen[k] = res
    for k, (dx, dy, ha, va, dist, _) in sorted(chosen.items()):
        x, y, text = items[k]
        arrow = dict(arrowstyle="-", lw=0.3, color=NOTE_GREY, shrinkA=0.5, shrinkB=2.2) if dist > 5 else None
        t = ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va=va,
                        fontsize=fontsize, color=color, zorder=6, arrowprops=arrow)
        t.set_in_layout(False)
        out.append(t)
    return out


def place_labels(ax, items, fontsize=SMALL_FONT, avoid_xy=(), avoid_lines=(), offsets=None, margin=6, pad=1.5):
    """Label points without overlap. `items`: [(x, y, text), ...] in data coordinates.
    Tries offsets (in points) in order and keeps the first position whose text box does not
    touch another label, a point in `avoid_xy`, a reference line in `avoid_lines`
    ([("h"|"v", value), ...]) or come within `margin` points of the panel edge. A thin leader line joins label and point."""
    fig = ax.figure
    fig.canvas.draw()
    fig.set_layout_engine("none")      # positions must not move while labels are tested
    r = fig.canvas.get_renderer()
    box_ax = ax.get_window_extent(r)
    pts = np.array([ax.transData.transform(p) for p in avoid_xy]) if len(avoid_xy) else np.zeros((0, 2))
    lines = [(k, ax.transData.transform((v, v))[0 if k == "v" else 1]) for k, v in avoid_lines]
    offsets = offsets or [(dx, dy, ha) for dy in (14, 20, 26, 34, 44, -14, -20, -26)
                          for dx in (-10, 10, 0, 5, -5, 8, 3, -20, 20)
                          for ha in ("right", "left", "center")]
    placed, out = [], []
    for x, y, text in items:
        for dx, dy, ha in offsets:
            kw = dict(xytext=(dx, dy), textcoords="offset points", fontsize=fontsize, ha=ha,
                      va="bottom" if dy > 0 else "top", linespacing=1.05, zorder=6)
            a = ax.annotate(text, (x, y), **kw)            # measured without its leader line
            a.set_in_layout(False)
            b = a.get_window_extent(r).padded(pad)
            ok = (b.x0 > box_ax.x0 + margin and b.x1 < box_ax.x1 - margin
                  and b.y0 > box_ax.y0 + margin and b.y1 < box_ax.y1 - margin
                  and not any(b.overlaps(o) for o in placed)
                  and not any(b.x0 <= px <= b.x1 and b.y0 <= py <= b.y1 for px, py in pts)
                  and not any((b.y0 <= c <= b.y1) if k == "h" else (b.x0 <= c <= b.x1) for k, c in lines))
            a.remove()
            if ok:
                a = ax.annotate(text, (x, y), **kw, arrowprops=dict(arrowstyle="-", lw=0.35, color="#000000",
                                                                    shrinkA=1, shrinkB=2))
                a.set_in_layout(False)
                placed.append(b); out.append(a)
                break
        else:
            raise RuntimeError(f"no free position for the label {text!r}")
    return out
