"""Shared publication figure style for the ProteoFlux audit.

Style contract (see README.md): left/bottom spines only at 0.75 pt black, no
gridlines, no background fill; outward ticks (major 2.5/0.75 pt, minor
1.5/0.6 pt); Arial with Helvetica and Liberation Sans fallbacks; 7 pt ticks,
8 pt axis labels, 8 pt bold panel letters outside the axes; axis labels carry
units in square brackets; bar y-axes start at zero; 180 mm double-column width;
vector output with pdf.fonttype 42.

Colour is hierarchy, not variety: black leads, #B3B3B3 is the subordinate
control axis, #B02418 is reserved for annotation and never for a data series.
Palettes live in config.yaml and are checked by validate_palette.py.
"""
from __future__ import annotations

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import AutoMinorLocator, MaxNLocator

MM = 1.0 / 25.4
PANEL_XY = (-0.34, 1.17)   # panel letter position, axes coordinates


def style():
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.bbox": None,   # keep the exact specified figure width
        "savefig.facecolor": "white", "figure.facecolor": "white",
        "axes.facecolor": "none",
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans",
                            "Nimbus Sans", "DejaVu Sans"],
        "font.size": 8,
        "axes.labelsize": 8, "axes.titlesize": 8, "axes.titleweight": "regular",
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "text.color": "black", "axes.labelcolor": "black",
        "axes.edgecolor": "black", "axes.linewidth": 0.75,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.color": "black", "ytick.color": "black",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.width": 0.75, "ytick.major.width": 0.75,
        "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        "xtick.minor.width": 0.6, "ytick.minor.width": 0.6,
        "lines.linewidth": 0.75,
        "legend.frameon": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def panel(ax, letter, xy=PANEL_XY):
    ax.text(xy[0], xy[1], letter, transform=ax.transAxes,
            fontsize=8, fontweight="bold", va="top", ha="left")


def minor_y(ax, n=2):
    ax.yaxis.set_minor_locator(AutoMinorLocator(n))


def minor_x(ax, n=2):
    ax.xaxis.set_minor_locator(AutoMinorLocator(n))


def zero_based(ax, vmax, nbins=5):
    ax.set_ylim(0, vmax)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=nbins, integer=False, steps=[1, 2, 2.5, 5, 10]))
    minor_y(ax)


def fw(cfg, frac=1.0):
    return cfg["figures"].get("width_mm", 180) * MM * frac


def save(fig, outdir, name, cfg, caption, manifest):
    for ext in cfg["figures"]["formats"]:
        kw = {"dpi": cfg["figures"]["png_dpi"]} if ext == "png" else {}
        fig.savefig(outdir / f"{name}.{ext}", **kw)
    plt.close(fig)
    manifest.append((name, caption))
    print(f"  {name}: " + ", ".join(cfg["figures"]["formats"]))


def label_points(ax, xs, ys, texts, fontsize=5.5, color="black"):
    """Place point labels greedily, skipping offsets that collide."""
    fig = ax.figure
    fig.canvas.draw()
    placed = []
    cands = [(2.6, 2.0), (2.6, -5.0), (-2.6, 2.0), (-2.6, -5.0),
             (0.0, 4.5), (0.0, -7.5), (5.5, -1.5), (-5.5, -1.5)]
    for x, y, t in zip(xs, ys, texts):
        px, py = ax.transData.transform((x, y))
        w, h = 3.1 * len(t), 7.0          # approximate label box, display units
        for dx, dy in cands:
            box = (px + dx, py + dy, px + dx + w, py + dy + h)
            if not any(box[0] < b[2] and b[0] < box[2] and
                       box[1] < b[3] and b[1] < box[3] for b in placed):
                placed.append(box)
                ax.annotate(t, (x, y), xytext=(dx, dy), textcoords="offset points",
                            fontsize=fontsize, color=color)
                break


def label_blocks(ax, order, cond, cc, y=1.02):
    """Direct-label contiguous condition blocks above the axes (no legend)."""
    start = 0
    for k in range(1, len(order) + 1):
        if k == len(order) or cond[order[k]] != cond[order[start]]:
            c = cond[order[start]]
            ax.text((start + k - 1) / 2, y, c, transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=7.5, color=cc[c])
            start = k


