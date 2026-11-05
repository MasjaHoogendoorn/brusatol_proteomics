"""The figure system: one style, one palette, one place for every figure.

All figures in this project are defined here and drawn through `style()`, so
visual standards are inherited rather than restated. Workflow script
`04_figures.py` only chooses which to draw and where to put them.

Style contract
--------------
Left and bottom spines only at 0.75 pt black; no gridlines; no background fill;
outward ticks (major 2.5/0.75 pt, minor 1.5/0.6 pt); Arial with Helvetica and
Liberation Sans fallbacks; 7 pt ticks, 8 pt axis labels, 8 pt bold panel letters
outside the axes; axis labels carry units in square brackets; bar axes start at
zero; 180 mm double-column width; PDF/SVG/600-dpi PNG with `pdf.fonttype` 42 and
`svg.fonttype` none, so text stays editable.

Colour contract
---------------
Every data colour is Okabe-Ito (Wong 2011, Nature Methods 8:441).

  hue                condition, everywhere   WT #2B2B2B, A #0072B2, B #E69F00
  fill on one accent observation coverage    both >=3/5 black filled,
                                             weaker 1-2/5 #CC79A7 open,
                                             one 0/5 #CC79A7 filled diamond
  single-hue ramp    continuous maps         tints of #009E73
  #767676            neutral ink             non-condition categories
  #B02418            annotation only         threshold and guide lines, never data

Coverage shares one accent hue split by fill because the palette has no second
entry that is both distinct from the condition hues and separable from #CC79A7
(bluish green sits 0.036 away in relative luminance). `check_palette()` is the
runnable version of these rules; the tests call it.
"""
from __future__ import annotations

import itertools
import math

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.transforms as mtransforms
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import AutoMinorLocator, MaxNLocator

MM = 1.0 / 25.4
OKABE_ITO = {"#000000", "#E69F00", "#56B4E9", "#009E73",
             "#F0E442", "#0072B2", "#D55E00", "#CC79A7"}
# Okabe-Ito's first entry is "black". #2B2B2B is that entry printed as charcoal:
# it carries the same meaning and is easier on the eye at 1.8 pt marker size,
# while staying far from every chromatic hue in the set. It is the only
# substitution the contract allows.
NEUTRAL_INK = {"#2B2B2B"}
COV_ORDER = ["both_ge3", "weaker_12", "one_zero"]
PROV_SIZE = 5.4


# --------------------------------------------------------------------------- #
# style
# --------------------------------------------------------------------------- #
def style() -> None:
    mpl.rcParams.update({
        "figure.dpi": 110,
        "savefig.bbox": None,          # keep the exact specified figure width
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


def panel(ax, letter, xy=(-0.24, 1.16)):
    ax.text(xy[0], xy[1], letter, transform=ax.transAxes,
            fontsize=8, fontweight="bold", va="top", ha="left")


def minor_y(ax, n=2):
    ax.yaxis.set_minor_locator(AutoMinorLocator(n))


def minor_x(ax, n=2):
    ax.xaxis.set_minor_locator(AutoMinorLocator(n))


def zero_based(ax, vmax, nbins=5):
    ax.set_ylim(0, vmax)
    ax.yaxis.set_major_locator(
        MaxNLocator(nbins=nbins, integer=False, steps=[1, 2, 2.5, 5, 10]))
    minor_y(ax)


def fw(cfg, frac=1.0):
    """Figure width in inches; 180 mm double column unless scaled."""
    return cfg["figures"].get("width_mm", 180) * MM * frac


def prov(ax, text, y=-0.40):
    """Provenance strip: matrix, filter, n, missing-value treatment, runs."""
    ax.text(0.0, y, text, transform=ax.transAxes, fontsize=PROV_SIZE,
            color="#5A5A5A", va="top", ha="left", linespacing=1.35)


def save(fig, outdir, name, cfg, caption, manifest):
    for ext in cfg["figures"]["formats"]:
        kw = {"dpi": cfg["figures"]["png_dpi"]} if ext == "png" else {}
        fig.savefig(outdir / f"{name}.{ext}", **kw)
    plt.close(fig)
    manifest.append((name, caption))
    print(f"  {name}: " + ", ".join(cfg["figures"]["formats"]))


# --------------------------------------------------------------------------- #
# shared plotting pieces
# --------------------------------------------------------------------------- #
def run_order(cond, conds):
    """Sample indices grouped by condition, in configured condition order."""
    return [i for c in conds for i in range(len(cond)) if cond[i] == c]


def condition_blocks(cond, order):
    start = 0
    for k in range(1, len(order) + 1):
        if k == len(order) or cond[order[k]] != cond[order[start]]:
            yield start, k - 1, cond[order[start]]
            start = k


def block_labels(ax, cond, order, cc, y=1.02):
    """Direct condition labels above contiguous blocks; replaces a legend."""
    for s, e, c in condition_blocks(cond, order):
        ax.text((s + e) / 2, y, c, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=7, color=cc[c])


def run_axis(ax, names, order, label="MS run"):
    ax.set_xticks(np.arange(len(order)))
    ax.set_xticklabels([names[i] for i in order], rotation=90, fontsize=6)
    ax.set_xlim(-0.8, len(order) - 0.2)
    ax.set_xlabel(label)


def boxes(ax, data, colours, positions, width=0.6, edge="black"):
    bp = ax.boxplot(data, positions=positions, widths=width, showfliers=False,
                    patch_artist=True, whis=(5, 95))
    for p, col in zip(bp["boxes"], colours):
        p.set(facecolor=col, edgecolor=edge, linewidth=0.5)
    for key in ("whiskers", "caps"):
        for ln in bp[key]:
            ln.set(color="black", linewidth=0.6)
    for ln in bp["medians"]:
        ln.set(color="white", linewidth=0.9)
    return bp


def coverage_class(min_observed):
    """Ordered coverage class from the SMALLER of the two per-condition counts.

    The workbook's `Observed_<contrast>` column is the maximum of the two sides
    and would hide the weaker one, so it is deliberately not used.
    """
    out = np.empty(len(min_observed), dtype=object)
    out[min_observed >= 3] = "both_ge3"
    out[(min_observed >= 1) & (min_observed <= 2)] = "weaker_12"
    out[min_observed == 0] = "one_zero"
    return out


def coverage_scatter(ax, x, y, klass, cfg, base_ms=2.1):
    """Scatter coloured by coverage, using the locked fill-split accent."""
    c = cfg["figures"]["coverage_colors"]
    m = cfg["figures"]["coverage_markers"]
    f = cfg["figures"]["coverage_filled"]
    # sparse classes first, the well-measured reference class last so it is never
    # buried by the flagged points drawn over it
    for k in ["weaker_12", "one_zero", "both_ge3"]:
        sel = klass == k
        if not sel.any():
            continue
        flag = k == "one_zero"
        ax.plot(np.asarray(x)[sel], np.asarray(y)[sel], ls="none", marker=m[k],
                ms=base_ms + 0.5 if flag else base_ms,
                mfc=c[k] if f[k] else "none", mec=c[k],
                mew=0 if f[k] else 0.5, alpha=0.9 if flag else 0.85,
                zorder={"weaker_12": 2, "one_zero": 3, "both_ge3": 4}[k],
                rasterized=True)


def coverage_handles(cfg):
    from matplotlib.lines import Line2D
    c, m = cfg["figures"]["coverage_colors"], cfg["figures"]["coverage_markers"]
    f, lab = cfg["figures"]["coverage_filled"], cfg["figures"]["coverage_labels"]
    return [Line2D([], [], marker=m[k], ls="", ms=4,
                   mfc=c[k] if f[k] else "none", mec=c[k], mew=0.6, label=lab[k])
            for k in COV_ORDER]


def sequential_cmap(cfg):
    cm = mpl.colors.LinearSegmentedColormap.from_list(
        "oi_sequential", cfg["figures"]["sequential_stops"])
    return cm.with_extremes(bad=cfg["figures"]["masked_cell"])


# --------------------------------------------------------------------------- #
# palette checks - the runnable form of the colour contract
# --------------------------------------------------------------------------- #
MACHADO_DEUTAN = [[0.367322, 0.860646, -0.227968],
                  [0.280085, 0.672501, 0.047413],
                  [-0.011820, 0.042940, 0.968881]]


def _lin(hexc):
    h = hexc.strip().lstrip("#")
    out = []
    for i in (0, 2, 4):
        c = int(h[i:i + 2], 16) / 255
        out.append(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4)
    return out


def rel_lum(hexc):
    r, g, b = _lin(hexc)
    return 0.2126 * r + 0.7152 * g + 0.0722 * b


def contrast(a, b):
    hi, lo = sorted((rel_lum(a), rel_lum(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def _oklab(rgb):
    r, g, b = rgb
    l = (0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b) ** (1 / 3)
    m = (0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b) ** (1 / 3)
    s = (0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b) ** (1 / 3)
    return (0.2104542553 * l + 0.7936177850 * m - 0.0040720468 * s,
            1.9779984951 * l - 2.4285922050 * m + 0.4505937099 * s,
            0.0259040371 * l + 0.7827717662 * m - 0.8086757660 * s)


def delta_e(c1, c2, deutan=False):
    """OKLab distance x100, optionally under Machado et al. 2009 deuteranopia."""
    def conv(c):
        rgb = _lin(c)
        if deutan:
            rgb = [min(1.0, max(0.0, sum(MACHADO_DEUTAN[i][j] * rgb[j]
                                         for j in range(3)))) for i in range(3)]
        return _oklab(rgb)
    return 100 * math.dist(conv(c1), conv(c2))


def check_palette(cfg, grey_gap=0.08, deutan_min=8.0, contrast_min=2.0):
    """Return a list of human-readable failures; empty means the palette holds."""
    f = cfg["figures"]
    bad = []
    data = set(f["condition_colors"].values()) | set(f["coverage_colors"].values())
    stray = {c for c in data if c.upper() not in (OKABE_ITO | NEUTRAL_INK)}
    if stray:
        bad.append(f"not Okabe-Ito: {sorted(stray)}")
    enc = [(f["coverage_colors"][k], f["coverage_filled"][k],
            f["coverage_markers"][k]) for k in COV_ORDER]
    if len(set(enc)) != len(enc):
        bad.append("two coverage classes share an encoding")
    cond = ({v.upper() for v in f["condition_colors"].values()}
            - {"#000000"} - NEUTRAL_INK)
    if {v.upper() for v in f["coverage_colors"].values()} & cond:
        bad.append("coverage reuses a chromatic condition hue")
    cov = sorted({f["coverage_colors"][k] for k in COV_ORDER})
    for a, b in itertools.combinations(cov, 2):
        if abs(rel_lum(a) - rel_lum(b)) < grey_gap:
            bad.append(f"{a}/{b} greyscale gap {abs(rel_lum(a)-rel_lum(b)):.3f}")
        if delta_e(a, b, deutan=True) < deutan_min:
            bad.append(f"{a}/{b} deuteranopia dE {delta_e(a,b,True):.1f}")
    for c in list(cov) + list(f["condition_colors"].values()):
        if contrast(c, "#ffffff") < contrast_min and c not in ({"#000000"} | NEUTRAL_INK):
            bad.append(f"{c} contrast {contrast(c,'#ffffff'):.2f}:1 against white")
    cm = mpl.colors.LinearSegmentedColormap.from_list("t", f["sequential_stops"])
    lum = [rel_lum(mpl.colors.to_hex(cm(x))) for x in np.linspace(0, 1, 16)]
    if not all(lum[i] > lum[i + 1] for i in range(len(lum) - 1)):
        bad.append("sequential scale is not monotonic in luminance")
    if lum[0] - lum[-1] < 0.7:
        bad.append(f"sequential scale spans only {lum[0]-lum[-1]:.2f} luminance")
    if rel_lum(f["masked_cell"]) <= lum[0]:
        bad.append("masked-cell tone sits inside the sequential ramp")
    return bad


# --------------------------------------------------------------------------- #
# MAIN FIGURES
# Each answers one question, named in its docstring.
# --------------------------------------------------------------------------- #
def m1_missingness(a, cfg, out, man, pfx):
    """How much is missing per run and condition, and how deep did each run go?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfx.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    pct = 100 * np.isnan(m["raw"]).mean(axis=1)
    med = np.array([np.nanmedian(m["lognorm"][i]) for i in range(a.n_obs)])
    order = run_order(cond, conds)
    x = np.arange(len(order))

    fig = plt.figure(figsize=(fw(cfg), 74 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.6, 1], height_ratios=[1, 1],
                          left=0.075, right=0.985, top=0.90, bottom=0.14,
                          hspace=0.34, wspace=0.30)
    ax_a, ax_c, ax_b = (fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]),
                        fig.add_subplot(gs[:, 1]))

    ax_a.bar(x, pct[order], width=0.72, color=[cc[cond[i]] for i in order], linewidth=0)
    ax_a.set_ylabel("Missing values [%]")
    zero_based(ax_a, 45)
    ax_a.set_xlim(-0.8, len(order) - 0.2)
    ax_a.tick_params(labelbottom=False)
    block_labels(ax_a, cond, order, cc)
    panel(ax_a, "A", (-0.105, 1.18))

    for k, i in enumerate(order):
        ax_c.plot(k, med[i], ls="none", marker="o", ms=4.2, mfc=cc[cond[i]],
                  mec="white", mew=0.5)
    ax_c.set_ylabel("Median protein\nquantity [log2]")
    ax_c.set_ylim(15, 19)
    minor_y(ax_c)
    run_axis(ax_c, names, order)
    panel(ax_c, "C", (-0.105, 1.12))

    rng = np.random.default_rng(0)
    for k, c in enumerate(conds):
        v = pct[cond == c]
        ax_b.plot(k + rng.uniform(-0.13, 0.13, v.size), v, ls="none", marker="o",
                  ms=4, mfc=cc[c], mec="white", mew=0.5, zorder=3)
        ax_b.plot([k - 0.28, k + 0.28], [np.median(v)] * 2, color=cc[c], lw=1.2, zorder=4)
    ax_b.set_xticks(range(len(conds)))
    ax_b.set_xticklabels(conds, fontsize=7)
    ax_b.set_xlim(-0.6, len(conds) - 0.4)
    ax_b.set_xlabel("Condition")
    ax_b.set_ylabel("Missing values [%]")
    zero_based(ax_b, 45)
    panel(ax_b, "B", (-0.30, 1.08))

    save(fig, out, "M1_missingness", cfg,
         "**Missing values and depth per MS run.** (A) percentage of the 3582 protein "
         "groups with no quantity in `layers['raw']` (filtered, censored, rolled-up protein "
         "quantities), per run, grouped by condition. (B) the same per condition, every "
         "replicate shown with the condition median; no mean or error bar is drawn, so the "
         "spread is the data rather than a summary of it. (C) the median log2 protein "
         "quantity of each run before normalisation, over measured cells only. Panels A and "
         "C share a run axis. Every missing value in A was filled by `lc_conmed` imputation "
         "in the matrix ProteoFlux fitted. Whether condition A's excess reflects reduced "
         "abundance or reduced sensitivity is not determined by these data.", man)


def m2_preprocessing(a, cfg, out, man, pfx):
    """What do the preprocessing stages do, and where do imputed values sit?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfx.matrices(a)
    imp = pfx.imputation_mask(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = run_order(cond, conds)
    ylim = (8, 25)

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 62 * MM),
                             width_ratios=[1.25, 1.25, 1])
    for ax, mat, title, letter in [
            (axes[0], m["lognorm"], "Before normalisation", "A"),
            (axes[1], m["normalized"], "After normalisation", "B")]:
        boxes(ax, [mat[i][np.isfinite(mat[i])] for i in order],
              [cc[cond[i]] for i in order], np.arange(len(order)))
        run_axis(ax, names, order)
        ax.set_ylim(*ylim)
        minor_y(ax)
        ax.set_title(title, fontsize=7.5, loc="left", pad=10)
        block_labels(ax, cond, order, cc, y=1.015)
        panel(ax, letter, (-0.22, 1.20))
    axes[0].set_ylabel("Protein quantity [log2]")

    ax = axes[2]
    pos, cols, data, ticks = [], [], [], []
    for k, c in enumerate(conds):
        sel = cond == c
        data += [m["X"][sel][~imp[sel]], m["X"][sel][imp[sel]]]
        cols += [cc[c], "white"]
        pos += [2 * k, 2 * k + 0.72]
        ticks.append(2 * k + 0.36)
    bp = boxes(ax, data, cols, pos, width=0.62)
    for j in (1, 3, 5):
        bp["boxes"][j].set(edgecolor=cc[conds[j // 2]], linewidth=0.8)
        bp["medians"][j].set(color=cc[conds[j // 2]])
    ax.set_xticks(ticks)
    ax.set_xticklabels(conds, fontsize=7)
    ax.set_xlabel("Condition")
    ax.set_xlim(-0.8, 2 * len(conds) - 0.5)
    ax.set_ylim(*ylim)
    minor_y(ax)
    ax.set_title("Analysis matrix", fontsize=7.5, loc="left", pad=10)
    ax.text(pos[0] - 0.32, np.percentile(data[0], 95) + 0.4, "measured",
            ha="left", va="bottom", fontsize=6)
    ax.text(pos[1], np.percentile(data[1], 5) - 0.5, "imputed",
            ha="center", va="top", fontsize=6)
    panel(ax, "C", (-0.28, 1.20))

    fig.subplots_adjust(left=0.075, right=0.99, top=0.84, bottom=0.26, wspace=0.30)
    save(fig, out, "M2_preprocessing", cfg,
         "**Protein quantity distributions through preprocessing.** (A) `layers['lognorm']`, "
         "log2 of the filtered, censored, rolled-up quantities, before normalisation. "
         "(B) `layers['normalized']`, after ProteoFlux's median equalisation, which is a "
         "single additive shift per run. (C) the analysis matrix `X`, with measured and "
         "`lc_conmed`-imputed values separated and pooled within each condition. A and B use "
         "measured values only. Boxes are median and interquartile range, whiskers the "
         "5th-95th percentiles. Equalising the medians makes runs comparable on this scale "
         "but does not make them equally reliable: each run's reference is its own observed "
         "set, which differs between runs.", man)


def m3_pca(a, cfg, out, man, pfx):
    """Is the separation of WT, A and B a property of measurement or of imputation?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    m = pfx.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    pct = 100 * np.isnan(m["raw"]).mean(axis=1)
    cc_mask = pfx.complete_case_mask(a)
    keep8 = names != "008"
    mk = {c: s for c, s in zip(conds, ["o", "^", "s"])}

    runs = [
        ("QC matrix\n(layers['centered'])", m["centered"], None,
         f"centered | n={a.n_vars} | QC fill | 15 runs"),
        ("Analysis matrix X\n(lc_conmed imputed)", m["X"], None,
         f"X | n={a.n_vars} | imputed | 15 runs"),
        ("Measured only\n(complete case)", m["normalized"][:, cc_mask], None,
         f"normalized | n={int(cc_mask.sum())} | no imputation | 15 runs"),
        ("Measured only,\n008 held out", m["normalized"][keep8][:, cc_mask], keep8,
         f"normalized | same n={int(cc_mask.sum())} | 14 runs"),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(fw(cfg), 72 * MM))
    for ax, (title, mat, keep, pv), letter in zip(axes, runs, "ABCD"):
        g = cond if keep is None else cond[keep]
        mi = pct if keep is None else pct[keep]
        nm = names if keep is None else names[keep]
        meta, sc = pfx.pca_summary(mat, g, mi, title, n_perm=9999, seed=0)
        for c in conds:
            s = g == c
            ax.plot(sc[s, 0], sc[s, 1], ls="none", marker=mk[c], ms=3.6,
                    mfc=cc[c], mec="white", mew=0.4)
        for k in range(len(nm)):
            ax.annotate(nm[k], (sc[k, 0], sc[k, 1]), xytext=(2.4, 1.8),
                        textcoords="offset points", fontsize=5.0)
        ax.set_xlabel(f"PC1 [{meta['pc1_var_pct']:.1f}% of variance]")
        ax.set_title(f"{title}\nsilhouette {meta['silhouette_condition']:.2f} | "
                     f"p {meta['permanova_p']:.3g}", fontsize=6.2, loc="left", pad=6)
        prov(ax, pv, y=-0.30)
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.32, 1.34))
    axes[0].set_ylabel("PC2 [% of variance]")
    for c, (fx, fy) in zip(conds, [(0.30, 0.97), (0.30, 0.88), (0.30, 0.79)]):
        axes[0].text(fx, fy, c, transform=axes[0].transAxes, fontsize=7,
                     color=cc[c], ha="left", va="top")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.76, bottom=0.34, wspace=0.40)
    save(fig, out, "M3_pca", cfg,
         "**What separates the conditions.** PCA of the same 15 runs under four "
         "representations, with condition separation quantified by silhouette on PC1-2 and "
         "PERMANOVA (9999 permutations). (A) the matrix ProteoFlux's own stored PCA was built "
         "on, which is `layers['centered']`, not the differential-analysis matrix. (B) the "
         "imputed matrix `X` that limma was fitted on. (C) only proteins measured in all 15 "
         "runs, nothing imputed. (D) the same proteins with run 008 held out, a sensitivity "
         "check, not an exclusion. Conditions cluster only in B; on measured values they "
         "barely separate, and with 008 held out the effect is no longer significant. PCA "
         "describes similarity and identifies no cause.", man)


def m4_volcano(a, cfg, out, man, pfx):
    """How does ProteoFlux significance relate to measurement coverage?"""
    red = cfg["figures"]["annotation_red"]
    thr = float(cfg["qvalue_threshold"])
    ev = pfx.evidence_tiers(a, cfg)
    xlim = np.ceil(np.nanmax(np.abs(ev.log2fc.to_numpy())) * 2) / 2
    ylim = np.ceil(np.nanmax(-np.log10(np.clip(ev.qvalue.to_numpy(), 1e-300, None)))) + 0.5

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 68 * MM), sharex=True, sharey=True)
    for ax, cn, letter in zip(axes, cfg["contrasts"], "ABC"):
        s = ev[ev.contrast == cn]
        y = -np.log10(np.clip(s.qvalue.to_numpy(), 1e-300, None))
        coverage_scatter(ax, s.log2fc.to_numpy(), y,
                         coverage_class(s.min_observed.to_numpy()), cfg)
        ax.axhline(-np.log10(thr), color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
        a_, b_ = cn.split("_vs_")
        ax.set_xlabel(f"log2 fold change, {a_} $-$ {b_}")
        ax.set_title(cn.replace("_vs_", " vs "), fontsize=7.5, loc="left", pad=6)
        ax.set_xlim(-xlim, xlim); ax.set_ylim(-0.6, ylim)
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.17 if letter != "A" else -0.26, 1.16))
    axes[0].set_ylabel("ProteoFlux q-value [$-$log10]")
    axes[-1].text(xlim * 0.97, -np.log10(thr) + 0.45, f"q = {thr}", ha="right",
                  va="bottom", fontsize=6, color=red)
    fig.legend(handles=coverage_handles(cfg), loc="lower center", ncol=3,
               fontsize=6.5, bbox_to_anchor=(0.5, -0.02), handletextpad=0.4,
               columnspacing=1.6)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.86, bottom=0.30, wspace=0.10)
    save(fig, out, "M4_volcano", cfg,
         "**ProteoFlux differential abundance against measurement coverage.** Fold changes "
         "and q-values are ProteoFlux's own `varm['log2fc']` and `varm['q_ebayes']` "
         "(moderated eBayes), plotted exactly as exported. Each of the 3582 protein groups is "
         "marked by how many of the 5 replicates were measured in the *weaker* of the two "
         "conditions, the smaller of the two condition-specific counts rather than the "
         "workbook's `Observed_<contrast>` column, which is the maximum. Axes are shared and "
         "nothing is clipped. Significance and measurement evidence are encoded separately, "
         "by vertical position and by fill: the points with the smallest q-values are "
         "overwhelmingly those with no measurement at all in one condition. A very small "
         "q-value here is not evidence of a reliable measurement.", man)


def m5_method_comparison(a, cfg, out, man, pfx, master, comp):
    """Does a missing-aware model support the original differential results?"""
    red = cfg["figures"]["annotation_red"]
    neutral = cfg["figures"]["neutral"]
    thr = float(cfg["qvalue_threshold"])
    cols = [cfg["figures"]["condition_colors"][c] for c in cfg["conditions"]]

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 70 * MM),
                             width_ratios=[1.15, 1, 1])

    ax = axes[0]
    t = master[master.contrast == "A_vs_WT"]
    coverage_scatter(ax, t.pf_log2fc.to_numpy(),
                     t.proda_normA_all15_log2fc.to_numpy(),
                     coverage_class(t.min_observed.to_numpy()), cfg)
    lim = 10
    ax.plot([-lim, lim], [-lim, lim], color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xlabel("ProteoFlux log2FC")
    ax.set_ylabel("proDA log2FC")
    ax.set_title("A vs WT, same normalisation and runs", fontsize=7, loc="left", pad=6)
    minor_x(ax); minor_y(ax)
    prov(ax, "all 3582 proteins | NA kept for proDA\n15 runs", y=-0.26)
    panel(ax, "A", (-0.28, 1.16))

    ax = axes[1]
    xs = np.arange(len(cfg["contrasts"]))
    for j, (col, lab, colr) in enumerate([
            ("pf", "ProteoFlux", "black"),
            ("robust", "proDA, 3+ of 4", cfg["figures"]["coverage_colors"]["one_zero"])]):
        vals = []
        for cn in cfg["contrasts"]:
            t = master[master.contrast == cn]
            vals.append(int(t.pf_significant.sum()) if col == "pf"
                        else int((t.n_proda_significant >= 3).sum()))
        ax.bar(xs + (j - 0.5) * 0.36, vals, width=0.33, color=colr, linewidth=0)
        for xi, v in zip(xs, vals):
            ax.text(xi + (j - 0.5) * 0.36, v + 28, str(v), ha="center",
                    fontsize=6, color=colr)
        ax.text(0.60, 0.97 - 0.09 * j, lab, transform=ax.transAxes, fontsize=6,
                color=colr, ha="left", va="top")
    ax.set_xticks(xs)
    ax.set_xticklabels([c.replace("_vs_", "\nvs ") for c in cfg["contrasts"]], fontsize=6)
    ax.set_xlabel("Contrast")
    ax.set_ylabel(f"Proteins with q < {thr}")
    zero_based(ax, 1300)
    prov(ax, "common universe: all 3582 proteins\nBH within each analysis and contrast",
         y=-0.46)
    panel(ax, "B", (-0.30, 1.16))

    ax = axes[2]
    b = pd.read_csv(cfg["output_dir"] / "differential" / "complete_case_benchmark.csv")
    xs = np.arange(len(b))
    for j, (col, lab, colr) in enumerate([
            ("ttest_bh_q_lt_005", "t-test", neutral),
            ("proda_bh_q_lt_005_matched_universe", "proDA", cols[1]),
            ("proteoflux_q_lt_005", "ProteoFlux", "black")]):
        ax.bar(xs + (j - 1) * 0.27, b[col].to_numpy(), width=0.25,
               color=colr, linewidth=0)
        for xi, v in zip(xs, b[col].to_numpy()):
            ax.text(xi + (j - 1) * 0.27, v + 10, str(int(v)), ha="center",
                    fontsize=5.8, color=colr)
        ax.text(0.50, 0.97 - 0.09 * j, lab, transform=ax.transAxes, fontsize=5.8,
                color=colr, ha="left", va="top")
    ax.set_xticks(xs)
    ax.set_xticklabels([c.replace("_vs_", "\nvs ") for c in b.contrast], fontsize=6)
    ax.set_xlabel("Contrast")
    ax.set_ylabel(f"Proteins with q < {thr}")
    zero_based(ax, 520)
    ax.set_xlabel("Contrast")
    ax.set_title("Proteins measured in all 15 runs", fontsize=7, loc="left", pad=6)
    prov(ax, f"n={int(b.n_complete_case.iloc[0])} | nothing imputed\nBH over the same set",
         y=-0.42)
    panel(ax, "C", (-0.30, 1.16))

    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.34, wspace=0.52)
    save(fig, out, "M5_method_comparison", cfg,
         "**ProteoFlux against a missing-aware model.** (A) fold changes for A vs WT from "
         "ProteoFlux and from proDA on the same normalisation and the same runs, so the only "
         "difference is how missing values are handled; agreement is close where both sides "
         "were measured and breaks down where one was not. (B) significant proteins per "
         "analysis over a common universe of all 3582 protein groups, BH applied within each "
         "analysis and contrast; counts are shown for completeness and are not a measure of "
         "model quality. (C) the control that settles whether proDA is merely conservative: "
         "on proteins measured in every run, where no model handles a missing value, an "
         "ordinary two-sample t-test and proDA agree, and both are far below ProteoFlux. The "
         "excess is therefore present even where nothing was imputed.", man)


def m6_examples(a, cfg, out, man, pfx, master):
    """What do the measurements behind these statistics actually look like?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfx.matrices(a)
    norm = m["normalized"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = run_order(cond, conds)
    ids = pd.Index(a.var_names.astype(str))
    t = master[master.contrast == "A_vs_WT"].set_index("protein_id").reindex(ids)

    def pick(mask, by, largest=True):
        c = np.flatnonzero(mask & np.isfinite(by))
        return None if c.size == 0 else c[np.argsort(by[c])[-1 if largest else 0]]

    best_n = int(t.n_proda_significant.max())
    chosen = [
        (f"Significant in {best_n} of 4\nproDA analyses",
         pick((t.n_proda_significant == best_n).to_numpy(),
              np.abs(t.proda_normA_all15_log2fc.to_numpy()))),
        ("Normalisation-sensitive",
         pick((t.sensitivity_label == "normalisation-sensitive").to_numpy(),
              np.abs(t.norm_sensitivity.to_numpy()))),
        ("Sample-008-sensitive",
         pick((t.sensitivity_label == "sample-008-sensitive").to_numpy(),
              np.abs(t.sample008_sensitivity_normA.to_numpy()))),
        ("ProteoFlux only,\nnot proDA",
         pick(t.pf_significant.to_numpy() & (t.n_proda_significant == 0).to_numpy(),
              -t.pf_qvalue.to_numpy())),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(fw(cfg), 78 * MM))
    floor = np.nanmin(norm) - 1.6
    for ax, (title, idx), letter in zip(axes, chosen, "ABCD"):
        if idx is None:
            ax.set_axis_off()
            continue
        for k, i in enumerate(order):
            v = norm[i, idx]
            if np.isfinite(v):
                ax.plot(k, v, ls="none", marker="o", ms=4, mfc=cc[cond[i]],
                        mec="white", mew=0.4)
            else:
                ax.plot(k, floor, ls="none", marker="o", ms=4, mfc="white",
                        mec=cc[cond[i]], mew=0.7)
        ax.axhline(floor + 0.9, color="#CCCCCC", lw=0.6, ls=(0, (2, 2)))
        ax.text(len(order) - 0.3, floor + 1.25, "not detected", fontsize=5.4,
                color="#6E6E6E", ha="right", va="bottom")
        run_axis(ax, names, order)
        ax.set_ylim(floor - 1.0, np.nanmax(norm[:, idx]) + 1.2)
        gene = str(a.var["GENE_NAMES"].iloc[idx]).split(";")[0][:16]
        ax.set_title(f"{title}\n{gene}", fontsize=6.3, loc="left", pad=8)
        r = t.iloc[idx]
        ax.text(0.03, 0.16,
                f"ProteoFlux  {r.pf_log2fc:+.2f}  q={r.pf_qvalue:.1e}\n"
                f"proDA normA {r.proda_normA_all15_log2fc:+.2f}  "
                f"q={r.proda_normA_all15_qvalue:.1e}\n"
                f"{int(r.unique_peptides)} precursors",
                transform=ax.transAxes, va="bottom", fontsize=5.2)
        block_labels(ax, cond, order, cc, y=1.015)
        minor_y(ax)
        panel(ax, letter, (-0.34, 1.32))
    axes[0].set_ylabel("Measured protein quantity [log2]")
    fig.text(0.075, 0.03,
             "Only measured values are plotted (layers['normalized']). Open circles mark "
             "runs with no measurement; imputed values are never shown.",
             fontsize=6.0, color="#5A5A5A", ha="left", va="bottom")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.74, bottom=0.25, wspace=0.36)
    save(fig, out, "M6_examples", cfg,
         "**Four protein groups, chosen by rule from the A vs WT contrast.** The largest "
         "effect among those significant in the greatest number of proDA analyses any "
         "protein achieves; the most normalisation-sensitive; the most sample-008-sensitive; "
         "and the ProteoFlux hit with the smallest q-value that no proDA analysis calls "
         "significant. Points are measured values only; open circles mark runs with no "
         "measurement. Panel D is sparse because the protein was barely measured - that "
         "sparsity is the explanation for the disagreement.", man)


# --------------------------------------------------------------------------- #
# SUPPLEMENTARY DIAGNOSTICS
# --------------------------------------------------------------------------- #
def s1_correlation(a, cfg, out, man, pfx):
    """Do runs resemble each other by condition, on measured values alone?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    neutral = cfg["figures"]["neutral"]
    m = pfx.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = run_order(cond, conds)
    fixed = pfx.complete_case_mask(a)
    n = a.n_obs
    Cfull = np.corrcoef(m["normalized"][:, fixed])
    C = Cfull[np.ix_(order, order)]
    off = C[np.triu_indices(n, 1)]
    vmin, vmax = np.floor(off.min() * 50) / 50, np.ceil(off.max() * 50) / 50
    shown = C.copy()
    np.fill_diagonal(shown, np.nan)

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 72 * MM), width_ratios=[1.45, 1])
    ax = axes[0]
    im = ax.imshow(shown, cmap=sequential_cmap(cfg), vmin=vmin, vmax=vmax)
    ax.set_xticks(range(n)); ax.set_yticks(range(n))
    ax.set_xticklabels([names[i] for i in order], rotation=90, fontsize=6)
    ax.set_yticklabels([names[i] for i in order], fontsize=6)
    for lab, i in zip(ax.get_xticklabels(), order):
        lab.set_color(cc[cond[i]])
    for lab, i in zip(ax.get_yticklabels(), order):
        lab.set_color(cc[cond[i]])
    for k in range(1, n):
        if cond[order[k]] != cond[order[k - 1]]:
            ax.axhline(k - 0.5, color="white", lw=1.2)
            ax.axvline(k - 0.5, color="white", lw=1.2)
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_xlabel("MS run")
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
    cb.set_label(f"Pearson r  ({vmin:.2f}-{vmax:.2f})", fontsize=7)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6, length=2.5, width=0.75, direction="out")
    panel(ax, "A", (-0.26, 1.06))

    ax = axes[1]
    rng = np.random.default_rng(0)
    within = {c: [] for c in conds}
    between = []
    for i in range(n):
        for j in range(i + 1, n):
            (within[cond[i]] if cond[i] == cond[j] else between).append(Cfull[i, j])
    cols = [(0, "between", np.array(between), neutral)] + \
           [(k + 1, c, np.array(within[c]), cc[c]) for k, c in enumerate(conds)]
    for x, lab, v, col in cols:
        ax.plot(x + rng.uniform(-0.17, 0.17, v.size), v, ls="none", marker="o",
                ms=2.6, mfc=col, mec="white", mew=0.25, alpha=0.9, zorder=3)
        ax.plot([x - 0.3, x + 0.3], [np.median(v)] * 2, color="black", lw=1.0, zorder=4)
    ax.set_xticks([c[0] for c in cols])
    ax.set_xticklabels(["between" if c[0] == 0 else f"within\n{c[1]}" for c in cols],
                       fontsize=6.5)
    ax.set_xlim(-0.6, len(cols) - 0.4)
    ax.set_ylabel("Pearson r")
    ax.set_xlabel("Run pairs")
    minor_y(ax)
    panel(ax, "B", (-0.34, 1.06))
    med = {("between" if x == 0 else f"within {lab}"): float(np.median(v))
           for x, lab, v, _ in cols}
    fig.subplots_adjust(left=0.085, right=0.985, top=0.93, bottom=0.22, wspace=0.52)
    save(fig, out, "S1_correlation", cfg,
         f"**Between-run correlation on measured values.** Pearson r over the "
         f"{int(fixed.sum())} protein groups measured in all 15 runs, from "
         "`layers['normalized']`, so every value uses the same proteins and no imputed value "
         "enters. (A) all run pairs on a single-hue scale, dark meaning more similar; the "
         f"r = 1 diagonal is left blank and the scale spans {vmin:.2f}-{vmax:.2f}, the range "
         "the off-diagonal values occupy, so small differences are visually expanded. (B) the "
         "same 105 pairwise values split into 30 within-condition and 75 between-condition "
         "pairs, with medians: " + ", ".join(f"{k} {v:.3f}" for k, v in med.items()) +
         ". Within-WT is the lowest of the four, pulled down by run 002, and the conditions "
         "do not separate. Note the pairs are not independent - each run appears in 14 of "
         "them - so these distributions are descriptive, not a test.", man)


def s2_detection(a, cfg, out, man, pfx):
    """Is condition A's extra missingness explained by protein abundance?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    obs = pfx.observed_counts(a, conds)
    det = pfx.detection_by_abundance(a, conds, reference="WT")

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 62 * MM))

    ax = axes[0]
    for c in conds:
        cum = [100 * (obs[c] >= k).mean() for k in range(1, 6)]
        ax.plot(range(1, 6), cum, marker="o", ms=3, color=cc[c], lw=0.9)
        ax.text(5.10, cum[-1] + {"WT": -3.2, "A": 0.0, "B": 3.2}[c], c,
                fontsize=7, color=cc[c], va="center")
    ax.set_xticks(range(1, 6))
    ax.set_xlim(0.8, 5.6)
    ax.set_xlabel("Observed in at least k replicates")
    ax.set_ylabel("Protein groups [%]")
    zero_based(ax, 100)
    prov(ax, "layers['raw'] | n=3582 | 15 runs", y=-0.34)
    panel(ax, "A", (-0.28, 1.14))

    ax = axes[1]
    for c in conds:
        ax.plot(det.ref_mid, det[f"detected_pct_{c}"], marker="o", ms=3,
                color=cc[c], lw=0.9)
        ax.text(det.ref_mid.iloc[0] - 0.4, det[f"detected_pct_{c}"].iloc[0], c,
                fontsize=7, color=cc[c], va="center", ha="right")
    ax.set_xlabel("WT abundance decile [log2]")
    ax.set_ylabel("Detected [%]")
    zero_based(ax, 105)
    ax.set_xlim(det.ref_mid.min() - 2.2, det.ref_mid.max() + 0.6)
    minor_x(ax)
    prov(ax, "binned by WT mean, so a protein's bin does\nnot depend on detection in the "
             "condition scored", y=-0.34)
    panel(ax, "B", (-0.30, 1.14))

    ax = axes[2]
    pat = {}
    for _, r in obs.iterrows():
        key = tuple(int(r[c] > 0) for c in conds)
        pat[key] = pat.get(key, 0) + 1
    keys = sorted(pat, key=lambda t: -pat[t])
    labels = ["+".join(c for c, b in zip(conds, t) if b) or "none" for t in keys]
    vals = [pat[t] for t in keys]
    colr = [cc[l] if l in cc else "black" for l in labels]
    y = np.arange(len(keys))[::-1]
    ax.barh(y, vals, color=colr, height=0.62, linewidth=0)
    ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=6.5)
    ax.set_xscale("log")
    ax.set_xlabel("Protein groups [count, log scale]")
    for yi, v in zip(y, vals):
        ax.text(v * 1.18, yi, str(v), va="center", fontsize=6)
    ax.set_xlim(1, max(vals) * 4)
    ax.tick_params(axis="y", length=0)
    prov(ax, "detected = at least one observed value\nin that condition", y=-0.34)
    panel(ax, "C", (-0.34, 1.14))

    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.30, wspace=0.52)
    save(fig, out, "S2_detection", cfg,
         "**Detection coverage.** (A) the share of the proteome reaching at least k "
         "observations in each condition. (B) detection rate against abundance estimated "
         "from WT alone, so a protein's bin does not depend on detection in the condition "
         "being scored: B tracks WT at every level while A falls far below both until the "
         "most abundant decile, so A's extra missingness is not explained by its proteins "
         "being less abundant. A genuine global abundance reduction in A would look the "
         "same, because median normalisation removes any global scale change. (C) which "
         "conditions each protein is seen in at all; no protein is detected only in A.", man)


def s3_normalisation(a, cfg, out, man, pfx, offs, comp):
    """How much do the estimated effects depend on the normalisation reference?"""
    cc = cfg["figures"]["condition_colors"]
    neutral = cfg["figures"]["neutral"]
    red = cfg["figures"]["annotation_red"]
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    m = pfx.matrices(a)
    fixed = pfx.complete_case_mask(a)
    order_idx = [i for c in conds for i in offs.index[offs.condition == c]]

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 66 * MM))

    ax = axes[0]
    x = np.arange(len(order_idx))
    ax.bar(x - 0.19, offs.offset_A_proteoflux.to_numpy()[order_idx], width=0.34,
           color="black", linewidth=0)
    ax.bar(x + 0.19, offs.offset_B_shared.to_numpy()[order_idx], width=0.34,
           color=neutral, linewidth=0)
    ax.axhline(0, color="black", lw=0.75)
    ax.set_xticks(x)
    ax.set_xticklabels([str(offs.loc[i, "sample"]) for i in order_idx],
                       rotation=90, fontsize=6)
    ax.set_xlabel("MS run")
    ax.set_ylabel("Normalisation offset [log2]")
    ax.set_xlim(-0.7, len(order_idx) - 0.3)
    minor_y(ax)
    ax.text(0.03, 0.12, "ProteoFlux", transform=ax.transAxes, fontsize=6, color="black")
    ax.text(0.03, 0.04, "shared-protein", transform=ax.transAxes, fontsize=6, color=neutral)
    prov(ax, "offsets from log2 layers['lognorm']\n15 runs", y=-0.52)
    panel(ax, "A", (-0.26, 1.14))

    ax = axes[1]
    gaps = (np.nanmedian(np.log2(m["raw"]), axis=1)
            - np.nanmedian(np.log2(m["raw"])[:, fixed], axis=1))
    order = run_order(cond, conds)
    for k, i in enumerate(order):
        ax.plot(k, gaps[i], ls="none", marker="o", ms=4, mfc=cc[cond[i]],
                mec="white", mew=0.4)
    ax.axhline(np.median(gaps), color=red, lw=0.6, ls=(0, (3, 2)))
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    run_axis(ax, names, order)
    ax.set_ylabel("Reference gap [log2]")
    minor_y(ax)
    prov(ax, "each run's own observed median minus its\nmedian over the shared set",
         y=-0.52)
    panel(ax, "B", (-0.30, 1.14))

    ax = axes[2]
    sub = comp[comp.subset == "all matched"]
    xs = np.arange(len(sub))
    ax.bar(xs, sub.sign_agreement_pct.to_numpy(), width=0.55, color="black", linewidth=0)
    ax.set_xticks(xs)
    ax.set_xticklabels([c.replace("_vs_", "\nvs ") for c in sub.contrast], fontsize=6.5)
    ax.set_xlabel("Contrast")
    ax.set_ylabel("Proteins keeping their sign [%]")
    zero_based(ax, 105)
    for xi, v in zip(xs, sub.sign_agreement_pct):
        ax.text(xi, v + 2, f"{v:.0f}", ha="center", fontsize=6)
    prov(ax, "condition-mean fold changes, observed\ncells only | all 3582 proteins", y=-0.52)
    panel(ax, "C", (-0.34, 1.14))

    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.36, wspace=0.50)
    save(fig, out, "S3_normalisation", cfg,
         "**Normalisation sensitivity.** (A) the per-run log2 offset each strategy applies: "
         "ProteoFlux equalises each run's median over that run's own observed proteins, the "
         "alternative over the proteins observed in all 15 runs. They agree for WT and B and "
         "diverge for the low-coverage A runs. (B) why: each run's own observed median sits "
         "about 1.1-1.35 log2 below its median over the shared set, but only 0.11 for run "
         "008, whose low-abundance tail is absent, so equalising the former pushes "
         "high-missingness runs down. (C) the consequence - the share of proteins whose fold "
         "change keeps its sign between the two strategies. Neither normalisation is "
         "established as correct; the alternative assumes the shared proteins are not "
         "themselves shifted by treatment, which is untested.", man)


def s4_significance_vs_evidence(a, cfg, out, man, pfx):
    """Is statistical significance concentrated among sparsely measured proteins?"""
    cc = cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    cov_c = cfg["figures"]["coverage_colors"]
    thr = float(cfg["qvalue_threshold"])
    ev = pfx.evidence_tiers(a, cfg)
    norm = pfx.matrices(a)["normalized"]
    imp_frac = pd.Series(np.isnan(norm).mean(axis=0), index=a.var_names.astype(str))
    cols = [cc["WT"], cc["A"], cc["B"]]
    mks = ["o", "^", "s"]

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 62 * MM))

    ax = axes[0]
    for cn, c, mk in zip(cfg["contrasts"], cols, mks):
        s = ev[ev.contrast == cn]
        ks = sorted(s.min_observed.unique())
        ys = [100 * s[s.min_observed == k].significant.mean() for k in ks]
        ax.plot(ks, ys, marker=mk, ms=3, color=c, lw=0.9)
        ax.text(ks[-1] + 0.12, ys[-1], cn.replace("_vs_", " vs "), fontsize=6,
                color=c, va="center")
    ax.set_xlabel("Observed replicates, weaker condition")
    ax.set_ylabel(f"Called significant [%]")
    zero_based(ax, 105)
    ax.set_xlim(-0.4, 6.8); ax.set_xticks(range(6))
    prov(ax, f"ProteoFlux q < {thr} as exported\nnothing recomputed", y=-0.34)
    panel(ax, "A", (-0.28, 1.14))

    ax = axes[1]
    bins = np.array([0, .001, .2, .4, .6, .8, 1.01])
    for cn, c, mk in zip(cfg["contrasts"], cols, mks):
        s = ev[ev.contrast == cn].set_index("feature")
        f = imp_frac.loc[s.index].to_numpy()
        xs, ys = [], []
        for i in range(len(bins) - 1):
            sel = (f >= bins[i]) & (f < bins[i + 1])
            if sel.sum() < 10:
                continue
            xs.append(100 * (bins[i] + bins[i + 1]) / 2)
            ys.append(100 * s.significant.to_numpy()[sel].mean())
        ax.plot(xs, ys, marker=mk, ms=3, color=c, lw=0.9)
    ax.set_xlabel("Imputed cells for that protein [%]")
    ax.set_ylabel("Called significant [%]")
    zero_based(ax, 105)
    minor_x(ax)
    prov(ax, "imputed = normalized NaN and X finite\nall 3582 proteins", y=-0.34)
    panel(ax, "B", (-0.30, 1.14))

    ax = axes[2]
    rv = pd.Series(np.asarray(a.uns["residual_variance"], float),
                   index=a.var_names.astype(str))
    s = ev[ev.contrast == "A_vs_WT"].set_index("feature")
    lo = s.min_observed.to_numpy()
    rng = np.random.default_rng(0)
    for j, (k, memb) in enumerate([("both_ge3", lo >= 3),
                                   ("weaker_12", (lo >= 1) & (lo <= 2)),
                                   ("one_zero", lo == 0)]):
        v = rv.loc[s.index].to_numpy()[memb]
        v = v[np.isfinite(v)]
        filled = cfg["figures"]["coverage_filled"][k]
        ax.plot(j + rng.uniform(-0.17, 0.17, v.size), v, ls="none",
                marker=cfg["figures"]["coverage_markers"][k], ms=1.5,
                mfc=cov_c[k] if filled else "none", mec=cov_c[k],
                mew=0 if filled else 0.3, alpha=0.4, rasterized=True)
        ax.plot([j - 0.3, j + 0.3], [np.median(v)] * 2, color=red, lw=1.0, zorder=5)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["both\n$\\geq$3 of 5", "weaker\n1-2 of 5", "one\n0 of 5"],
                       fontsize=6)
    ax.set_xlabel("Observation coverage")
    ax.set_ylabel("limma residual variance")
    zero_based(ax, 1.2)
    ax.set_xlim(-0.6, 2.6)
    prov(ax, "A vs WT | red bar = median\ny-axis truncated at 1.2; maximum 4.32", y=-0.34)
    panel(ax, "C", (-0.32, 1.14))

    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.30, wspace=0.50)
    save(fig, out, "S4_significance_vs_evidence", cfg,
         "**Significance against measurement evidence, using ProteoFlux q-values exactly as "
         "exported.** (A) the share of proteins called significant rises steeply as the "
         "weaker condition of a contrast loses observations. (B) the same against the "
         "fraction of a protein's cells that were imputed. (C) limma's residual variance "
         "collapses for proteins with an unobserved condition, which is the mechanism: "
         "`lc_conmed` fills a missing block from a narrow distribution below the detection "
         "limit, leaving almost no within-condition spread and so a very small t "
         "denominator. Nothing here is recomputed.", man)


# --------------------------------------------------------------------------- #
# FILTERING FIGURES (stage 4 feeds these)
# --------------------------------------------------------------------------- #
def headline(fig, text, y=0.985):
    """The one sentence the figure is making. Declarative, derived from the
    numbers being plotted, never a causal claim the data cannot carry."""
    fig.text(0.013, y, text, fontsize=8.5, fontweight="bold", va="top", ha="left")


STRATEGY_LABEL = {"original": "Original", "coverage": "Coverage $\\geq$3/5",
                  "biology": "Biological exclusions", "combined": "Combined"}


# --------------------------------------------------------------------------- #
# Contrast-specific filtering (stage 4b)                                       #
# --------------------------------------------------------------------------- #
CONTRAST_LABEL = {"original": "Original",
                  "coverage": "Contrast-specific $\\geq$3/5",
                  "biology": "Biological exclusions",
                  "combined": "Combined"}


def _volcano_grid(cfg, long, *, q_col, col_labels, footer, pfx,
                  strategies=("original", "coverage", "biology", "combined")):
    """3 contrasts x 4 strategies of volcanoes sharing one set of rules.

    Each panel shows exactly the proteins that entered that analysis: nothing a
    filter removed is drawn, and every coordinate in a panel comes from the one
    fit named in that panel's column. Colour is condition, as everywhere else:
    a protein that clears both thresholds is drawn in the colour of the
    condition it is higher in, so the direction of every hit is readable
    without consulting the axis; tested proteins that clear neither are grey.

    Axis limits are shared across a row and taken from the widest strategy, so
    panels stay comparable and no point is clipped.
    """
    red = cfg["figures"]["annotation_red"]
    cc = cfg["figures"]["condition_colors"]
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg.get("log2fc_threshold", 1.0))
    dull = "#C4C4C4"
    contrasts = cfg["contrasts"]
    fig, axes = plt.subplots(len(contrasts), len(strategies),
                             figsize=(fw(cfg), 150 * MM))

    def shown(t):
        """The proteins this panel's analysis actually tested."""
        if "retained" in t:
            t = t[t.retained.to_numpy().astype(bool)]
        return (t.log2fc.to_numpy(dtype=float),
                t[q_col].to_numpy(dtype=float))

    for r, cn in enumerate(contrasts):
        up, down = pfx.contrast_conditions(cn)      # positive log2FC = higher in `up`
        rows = long[long.contrast == cn]
        xs, ys = [], []
        for s in strategies:
            fc, q = shown(rows[rows.strategy == s])
            xs.append(fc)
            ys.append(-np.log10(np.clip(q, 1e-300, None)))
        xall, yall = np.concatenate(xs), np.concatenate(ys)
        xlim = np.ceil(np.nanmax(np.abs(xall)) * 2) / 2
        # headroom for the two count labels, so they never sit on a point
        ymax = np.ceil(np.nanmax(yall[np.isfinite(yall)])) * 1.16 + 0.5

        for c, s in enumerate(strategies):
            ax = axes[r, c]
            fc, q = shown(rows[rows.strategy == s])
            yy = -np.log10(np.clip(q, 1e-300, None))
            hit = (q < thr) & (np.abs(fc) >= fcthr)

            ax.plot(fc[~hit], yy[~hit], ls="none", marker="o", ms=1.7, mfc=dull,
                    mec="none", zorder=3, rasterized=True)
            for sel, col in ((hit & (fc > 0), cc[up]), (hit & (fc < 0), cc[down])):
                ax.plot(fc[sel], yy[sel], ls="none", marker="o", ms=2.1, mfc=col,
                        mec="none", zorder=4, rasterized=True)

            ax.axhline(-np.log10(thr), color=red, lw=0.6, ls=(0, (3, 2)), zorder=2)
            for v in (-fcthr, fcthr):
                ax.axvline(v, color=red, lw=0.6, ls=(0, (1.5, 2)), zorder=2)
            ax.set_xlim(-xlim, xlim)
            ax.set_ylim(-0.6, ymax)
            bb = dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.85)
            ax.text(0.03, 0.975, f"{int(hit.sum())} significant", transform=ax.transAxes,
                    va="top", fontsize=6.3, fontweight="bold", bbox=bb, zorder=5)
            ax.text(0.03, 0.885, f"{len(fc)} tested", transform=ax.transAxes,
                    va="top", fontsize=5.8, color="#5A5A5A", bbox=bb, zorder=5)
            if r == 0:
                ax.set_title(col_labels[s], fontsize=7, loc="center", pad=6)
            if c == 0:
                ax.set_ylabel(f"{cn.replace('_vs_', ' vs ')}\nq-value [$-$log10]",
                              fontsize=7)
                # colour key for this row; hue means condition as it does everywhere
                ax.text(0.02, 0.055, f"higher in {down}", transform=ax.transAxes,
                        fontsize=5.8, color=cc[down], ha="left", va="center")
                ax.text(0.98, 0.055, f"higher in {up}", transform=ax.transAxes,
                        fontsize=5.8, color=cc[up], ha="right", va="center")
            else:
                ax.set_yticklabels([])
            if r == len(contrasts) - 1:
                ax.set_xlabel("log2 fold change", fontsize=7, labelpad=2)
            minor_x(ax); minor_y(ax)
    for ax, letter in zip(axes[:, 0], "ABC"):
        panel(ax, letter, (-0.46, 1.10))
    fig.text(0.115, 0.010, footer, fontsize=6.0, color="#5A5A5A", ha="left",
             va="bottom", linespacing=1.5)
    # one footer line is ~3.2 mm of a 150 mm figure; three lines clear the axis
    # labels at 0.135, so each further line needs that much again
    bottom = 0.135 + 0.021 * max(0, footer.count("\n") + 1 - 3)
    fig.subplots_adjust(left=0.115, right=0.985, top=0.95, bottom=bottom,
                        wspace=0.18, hspace=0.30)
    return fig


def s5_filtered_volcano_grid(cfg, out, man, long, pfx):
    """Q: which published results survive contrast-specific coverage?"""
    fig = _volcano_grid(
        cfg, long, q_col="q_recomputed", col_labels=CONTRAST_LABEL, pfx=pfx,
        footer="Same model, filtered - ProteoFlux's own model. Fold changes and p-values are "
               "unchanged; only BH is re-applied, within each panel's own testing "
               "universe.\nEach panel contains only the proteins that universe "
               "contains; nothing a filter removed is drawn.\nColoured: q < 0.05 and "
               "|log2FC| \u2265 1, in the colour of the condition the protein is higher "
               "in.   Grey: tested, below a threshold.")
    save(fig, out, "S5_filtered_volcano_grid", cfg,
         "**Contrast-specific filtering applied to the shipped ProteoFlux results "
         "(same model, filtered).** Rows are contrasts, columns filtering strategies. A protein "
         "is eligible for a contrast when it has at least three observed values in "
         "each of that contrast's two conditions; the third condition is not "
         "consulted. Black points are retained proteins with Benjamini-Hochberg "
         "re-applied to their original p-values within that strategy's testing "
         "universe. Each panel contains only the proteins that entered that analysis; "
         "proteins the filter removed are not drawn, so no panel carries coordinates "
         "from more than one testing universe. Coloured points clear both q < 0.05 and "
         "|log2 fold change| $\\geq$ 1, the two dotted verticals, and take the colour of "
         "the condition they are higher in - a positive fold change favours the first "
         "condition named in the row. Grey points were tested and miss at least one "
         "threshold. Each panel states both counts. The model, the fold changes and "
         "the p-values are "
         "ProteoFlux's own and are **not** recomputed, so this panel shows which "
         "published results meet the new coverage requirement, not what a filtered "
         "analysis would conclude - for that, see S6, which refits.", man)


def s6_refit_volcano_grid(cfg, out, man, refit, pfx):
    """Q: what survives when the analysis itself is redone after filtering?"""
    long = refit.rename(columns={"log2fc_refit": "log2fc", "q_refit": "q"})
    fig = _volcano_grid(
        cfg, long, q_col="q", col_labels=CONTRAST_LABEL, pfx=pfx,
        footer="Refit after filtering. Normalisation, lc_conmed imputation and limma were "
               "redone on each contrast's own two conditions (10 runs, residual df 8)\n"
               "using ProteoFlux v1.10.4's own code, so the four columns differ only in "
               "the protein set.\nEach panel contains only the proteins its own refit "
               "tested; a filtered refit never fitted the rest.\nColoured: q < 0.05 and "
               "|log2FC| \u2265 1, in the colour of the condition the protein is higher "
               "in.   Grey: tested, below a threshold.")
    save(fig, out, "S6_refit_volcano_grid", cfg,
         "**Differential abundance refitted after contrast-specific filtering "
         "(refit after filtering).** For every panel the pipeline was rerun from log2 "
         "intensities: median equalisation, `lc_conmed` imputation and the limma "
         "eBayes fit, restricted to the contrast's two conditions and to the protein "
         "set named by the column. The implementation is ProteoFlux v1.10.4's own "
         "code. Each panel contains only the proteins its own refit tested: a filtered "
         "refit never fitted the proteins its filter removed, so they have no statistic "
         "here and are not drawn. Coloured points clear both q < 0.05 and |log2 fold "
         "change| $\\geq$ 1, the two dotted verticals, and take the colour of the "
         "condition they are higher in; grey points were tested and miss at least one "
         "threshold. Each panel states both counts, and axis limits are shared within a "
         "row so the columns stay comparable. Refitting the shipped configuration "
         "unchanged reproduces its "
         "statistics to within float32 storage precision, so differences here are "
         "caused by the filtering and by the pairwise design, not by the "
         "reimplementation. The `Original` column applies no protein filter and is "
         "therefore the control for the pairwise design: the step from it to "
         "`Contrast-specific` is the filtering effect alone. No panel mixes two "
         "models.", man)


# --------------------------------------------------------------------------- #
# MAIN FILTERING FIGURES                                                       #
#                                                                              #
# Three figures, in the order a reader needs them: what filtering does to the  #
# measurement scale (F1), what the missing values actually are (F2), and what  #
# both do to the reported result (F3). The exhaustive volcano grids are        #
# supplementary; they are evidence, not argument.                              #
# --------------------------------------------------------------------------- #
def _dotted_zero(ax, cfg, vertical=True):
    red = cfg["figures"]["annotation_red"]
    (ax.axvline if vertical else ax.axhline)(0, color=red, lw=0.6, ls=(0, (3, 2)),
                                             zorder=1)


def f1_normalisation(cfg, out, man, offsets, refit_offsets, pfx):
    """Q: does the choice of protein set move the normalisation reference?

    A: the coverage filter does, by condition; the biological exclusions do not.
    """
    cc = cfg["figures"]["condition_colors"]
    grey = cfg["figures"]["neutral"]
    conds = cfg["conditions"]

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 72 * MM), width_ratios=[1.45, 1])

    # ---- A: per run, global filter -------------------------------------- #
    ax = axes[0]
    o = offsets.copy()
    o["_k"] = [conds.index(c) for c in o.condition]
    o = o.sort_values(["_k", "sample"]).reset_index(drop=True)
    y = np.arange(len(o))[::-1]
    _dotted_zero(ax, cfg)
    for i, r in o.iterrows():
        ax.plot([r.delta_biology, r.delta_coverage], [y[i], y[i]], color="#D9D9D9",
                lw=0.7, zorder=2, solid_capstyle="butt")
    ax.scatter(o.delta_biology, y, s=11, marker="^", facecolors="none",
               edgecolors=grey, linewidths=0.7, zorder=3)
    ax.scatter(o.delta_coverage, y, s=13, marker="o",
               color=[cc[c] for c in o.condition], zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels(o["sample"], fontsize=5.8)
    ax.set_ylim(-0.8, len(o) - 0.2)
    ax.set_xlabel("Change in normalisation offset [log$_2$]")
    ax.set_ylabel("MS run")
    minor_x(ax)
    # condition brackets, so hue is read as condition and not as strategy
    for c in conds:
        yy = y[o.condition.to_numpy() == c]
        ax.text(1.005, (yy.min() + yy.max()) / 2, c, transform=
                mtransforms.blended_transform_factory(ax.transAxes, ax.transData),
                color=cc[c], fontsize=7.5, va="center", ha="left")
    ax.set_title("Global $\\geq$3/5 filter", fontsize=7.5, pad=4)
    panel(ax, "A", (-0.155, 1.10))
    # key in the upper right, where no run has a marker
    ax.scatter([0.665], [0.965], s=13, marker="o", color="#2B2B2B",
               transform=ax.transAxes, clip_on=False)
    ax.text(0.695, 0.965, "coverage filter", transform=ax.transAxes, fontsize=6.4,
            va="center")
    ax.scatter([0.665], [0.905], s=11, marker="^", facecolors="none", edgecolors=grey,
               linewidths=0.7, transform=ax.transAxes, clip_on=False)
    ax.text(0.695, 0.905, "biological exclusions", transform=ax.transAxes,
            fontsize=6.4, va="center", color=grey)

    # ---- B: per contrast, contrast-specific filter ----------------------- #
    ax = axes[1]
    rows = []
    for cn in cfg["contrasts"]:
        a, b = pfx.contrast_conditions(cn)
        g = (refit_offsets[refit_offsets.contrast == cn]
             .groupby(["strategy", "condition"])["shift"].mean())
        base = g[("original", a)] - g[("original", b)]
        rows.append({"contrast": cn,
                     "coverage": (g[("coverage", a)] - g[("coverage", b)]) - base,
                     "biology": (g[("biology", a)] - g[("biology", b)]) - base})
    t = pd.DataFrame(rows)
    yy = np.arange(len(t))[::-1]
    _dotted_zero(ax, cfg)
    for i, r in t.iterrows():
        ax.plot([r.biology, r.coverage], [yy[i], yy[i]], color="#D9D9D9", lw=0.7,
                zorder=2)
        ax.annotate(f"{r.coverage:+.2f}", (r.coverage, yy[i]), xytext=(0, 7),
                    textcoords="offset points", ha="center", fontsize=6.2)
    ax.scatter(t.biology, yy, s=11, marker="^", facecolors="none", edgecolors=grey,
               linewidths=0.7, zorder=3)
    ax.scatter(t.coverage, yy, s=13, marker="o", color="#2B2B2B", zorder=4)
    ax.set_yticks(yy)
    ax.set_yticklabels([c.replace("_vs_", " vs ") for c in t.contrast], fontsize=7)
    ax.set_ylim(-0.6, len(t) - 0.4)
    ax.set_xlim(-0.06, max(0.45, t.coverage.max() * 1.25))
    ax.set_xlabel("Shift in the contrast's fold change [log$_2$]")
    minor_x(ax)
    ax.set_title("Contrast-specific $\\geq$3/5 filter", fontsize=7.5, pad=4)
    panel(ax, "B", (-0.26, 1.10))

    headline(fig, "Coverage filtering moves the normalisation reference by condition; "
                  "biological exclusions leave it unchanged")
    fig.subplots_adjust(left=0.090, right=0.955, top=0.845, bottom=0.115, wspace=0.40)
    save(fig, out, "F1_normalisation", cfg,
         "**Effect of the protein set on the normalisation reference.** Offsets were "
         "re-estimated on each strategy's own protein subset from observed values only, "
         "using ProteoFlux's median-equalisation rule, and are shown as the change from "
         "the unfiltered estimate. (**A**) one row per MS run under the global "
         "$\\geq$3/5 filter; filled circles are the coverage filter, coloured by "
         "condition, open triangles the biological exclusions, and the grey segment "
         "joins the two strategies for that run. (**B**) under the contrast-specific "
         "filter, the net shift each strategy introduces into that contrast's fold "
         "change, measured inside the pairwise refit relative to the same refit with no "
         "protein filter; labels give the coverage value. B vs WT is the contrast whose "
         "scale is least disturbed, because its filter removes fewest proteins. A shift "
         "is a change in the reference against which abundances are expressed, not "
         "evidence of a biological difference.", man)


def f2_missingness(cfg, out, man, miss, asym, cfg_bands, pfx):
    """Q: what are the missing values?

    A: detection probability rises with abundance measured elsewhere, and A
    detects least at matched abundance. The exceptions are not high-abundance.
    """
    cc = cfg["figures"]["condition_colors"]
    grey = cfg["figures"]["neutral"]
    conds = cfg["conditions"]
    nrep = 5

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 70 * MM), width_ratios=[1.25, 1])

    # ---- A: detection rate against abundance elsewhere ------------------- #
    ax = axes[0]
    nbin = 10
    per_bin = {}
    first = {}
    for c in conds:
        ref = miss[f"reference_log2_excl_{c}"].to_numpy(dtype=float)
        obs = miss[f"observed_{c}"].to_numpy(dtype=float)
        ok = np.isfinite(ref)
        ref, obs = ref[ok], obs[ok]
        edges = np.quantile(ref, np.linspace(0, 1, nbin + 1))
        idx = np.clip(np.digitize(ref, edges[1:-1]), 0, nbin - 1)
        x = np.array([np.median(ref[idx == b]) for b in range(nbin)])
        rate = np.array([obs[idx == b].mean() / nrep for b in range(nbin)])
        per_bin[c] = int(np.bincount(idx, minlength=nbin).min())
        ax.plot(x, 100 * rate, marker="o", ms=3.0, lw=1.0, color=cc[c],
                label=c, zorder=3)
        first[c] = (x[0], 100 * rate[0])
    # label each curve at its left end, nudged apart where two curves meet
    order = sorted(conds, key=lambda c: first[c][1])
    used = []
    for c in order:
        x0, y0 = first[c]
        while any(abs(y0 - u) < 6 for u in used):
            y0 += 6
        used.append(y0)
        ax.annotate(c, (x0, y0), xytext=(-7, 0), textcoords="offset points",
                    color=cc[c], fontsize=7.5, va="center", ha="right",
                    fontweight="bold")
    ax.set_xlabel("Abundance in the other two conditions [log$_2$]")
    ax.set_ylabel("Replicates detected [%]")
    ax.set_ylim(0, 104)
    ax.set_xlim(left=ax.get_xlim()[0] - 0.7)
    minor_x(ax); minor_y(ax)
    ax.text(0.97, 0.06, f"abundance deciles, n $\\geq$ {min(per_bin.values())} per point",
            transform=ax.transAxes, fontsize=6.2, color=grey, va="bottom", ha="right")
    panel(ax, "A", (-0.165, 1.11))

    # ---- B: the proteins the abundance explanation does not cover -------- #
    ax = axes[1]
    allref = np.concatenate([miss[f"reference_log2_excl_{c}"].to_numpy(dtype=float)
                             for c in conds])
    allref = allref[np.isfinite(allref)]
    t1, t2 = np.percentile(allref, [33.3333, 66.6667])
    ax.hist(allref, bins=60, color="#E8E8E8", zorder=1)
    for v in (t1, t2):
        ax.axvline(v, color=grey, lw=0.6, ls=(0, (2, 2)), zorder=2)
    hmax = ax.get_ylim()[1]
    ax.set_ylim(0, hmax * 1.58)
    rng = np.random.default_rng(0)
    slot = 0
    for c in conds:
        sel = asym[asym.pattern.str.startswith(c + " ")]
        if sel.empty:
            continue
        yj = hmax * (1.05 + 0.11 * rng.random(len(sel)))
        ax.scatter(sel.reference_log2, yj, s=9, color=cc[c], zorder=4)
        ax.text(0.985, 0.875 - 0.072 * slot, f"missing in {c}, n = {len(sel)}",
                transform=ax.transAxes, color=cc[c], fontsize=6.4, va="top",
                ha="right")
        slot += 1
    for v, lab in ((allref.min() / 2 + t1 / 2, "low"), ((t1 + t2) / 2, "intermediate"),
                   ((t2 + allref.max()) / 2, "high")):
        ax.text(v, hmax * 1.50, lab, ha="center", fontsize=6.4, color=grey)
    ax.set_xlabel("Abundance in the other two conditions [log$_2$]")
    ax.set_ylabel("Protein groups")
    minor_x(ax)
    ax.set_title(f"All protein groups (bars), and the {len(asym)} absent from one\n"
                 "condition yet seen in all 5 runs of both others (points)",
                 fontsize=7, pad=4)
    panel(ax, "B", (-0.235, 1.11))

    headline(fig, "Detection probability rises with abundance, and condition A "
                  "detects least at matched abundance")
    fig.subplots_adjust(left=0.078, right=0.965, top=0.785, bottom=0.135, wspace=0.34)
    save(fig, out, "F2_missingness", cfg,
         "**Missingness against abundance measured elsewhere.** Abundance is the median "
         "normalised log$_2$ intensity over the other two conditions only, so it never "
         "uses the values that are missing, and is defined only for proteins seen "
         "somewhere else. (**A**) proteins are split into deciles of that abundance "
         "within each condition; points give the mean percentage of the five replicates "
         "in which the protein was observed in `layers['raw']`, before imputation. All "
         "three curves rise with abundance; condition A lies below WT and B across the "
         "range, so A detects fewer proteins at matched abundance. (**B**) the "
         "distribution of that abundance for all protein groups, with dashed tertile "
         "boundaries, and above it the individual proteins absent from one condition "
         "while observed in all five runs of both others, coloured by the condition "
         "they are missing from and jittered vertically for legibility. None of them is "
         "high-abundance. Low abundance elsewhere makes a detection-limit explanation "
         "plausible; it does not establish one, and non-detection is not evidence of "
         "biological absence.", man)


def f3_differential(cfg, out, man, counts_a, counts_b, retention, refit, evidence,
                    cfg_thr, pfx):
    """Q: what do these analytical choices do to the reported findings?

    A: the hit count falls by one to two orders of magnitude, and the cause is
    filtering and refitting rather than the multiple-testing correction.
    """
    grey = cfg["figures"]["neutral"]
    accent = cfg["figures"]["accent"]
    ink = "#2B2B2B"
    contrasts = cfg["contrasts"]
    labels = [c.replace("_vs_", " vs ") for c in contrasts]

    fig = plt.figure(figsize=(fw(cfg), 78 * MM))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.30, 1.0, 1.0], wspace=0.46,
                          left=0.085, right=0.955, top=0.775, bottom=0.155)

    # ---- A: hits at each analytical step --------------------------------- #
    ax = fig.add_subplot(gs[0, 0])
    steps = [("Published", "A", "original"), ("Filtered\n(same model)", "A", "coverage"),
             ("Refit, no filter", "B", "original"), ("Refit + filter", "B", "coverage")]
    yy = np.arange(len(contrasts))[::-1]
    for i, cn in enumerate(contrasts):
        vals = []
        for _, which, strat in steps:
            if which == "A":
                r = counts_a[(counts_a.contrast == cn) & (counts_a.strategy == strat)]
                vals.append(int(r.significant_recomputed_bh.iloc[0]))
            else:
                r = counts_b[(counts_b.contrast == cn) & (counts_b.strategy == strat)]
                vals.append(int(r.significant_refit.iloc[0]))
        v = np.maximum(np.array(vals, float), 0.7)
        ax.plot(v[:2], [yy[i]] * 2, color=ink, lw=0.8, zorder=2)
        ax.plot(v[2:], [yy[i]] * 2, color=accent, lw=0.8, zorder=2)
        ax.scatter(v[:2], [yy[i]] * 2, s=[16, 22], marker="o",
                   facecolors=["none", ink], edgecolors=ink, linewidths=0.8, zorder=3)
        ax.scatter(v[2:], [yy[i]] * 2, s=[16, 22], marker="s",
                   facecolors=["none", accent], edgecolors=accent, linewidths=0.8,
                   zorder=3)
        for k in (1, 3):
            ax.annotate(f"{vals[k]}", (v[k], yy[i]), xytext=(0, 7 if k == 1 else -11),
                        textcoords="offset points", ha="center", fontsize=6.4,
                        color=ink if k == 1 else accent, fontweight="bold")
        ax.annotate(f"{vals[0]}", (v[0], yy[i]), xytext=(0, 7),
                    textcoords="offset points", ha="center", fontsize=6.2, color=grey)
        ax.annotate(f"{vals[2]}", (v[2], yy[i]), xytext=(0, -11),
                    textcoords="offset points", ha="center", fontsize=6.2,
                    color="#7FBFAA")
    ax.set_xscale("log")
    ax.set_xlim(0.55, 2200)
    ax.set_xticks([1, 10, 100, 1000])
    ax.set_xticklabels(["1", "10", "100", "1000"])
    ax.set_yticks(yy); ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_ylim(-0.55, len(contrasts) + 0.45)
    ax.set_xlabel("Proteins at q < 0.05")
    panel(ax, "A", (-0.27, 1.11))
    for txt, col, mk, fy in (("published → filtered, same model", ink, "o", 0.965),
                             ("refit without → with filter", accent, "s", 0.895)):
        ax.scatter([0.035], [fy], s=18, marker=mk, color=col, transform=ax.transAxes,
                   clip_on=False)
        ax.text(0.075, fy, txt, transform=ax.transAxes, fontsize=6.4, va="center",
                color=col)

    # ---- B: what the filter keeps ---------------------------------------- #
    ax = fig.add_subplot(gs[0, 1])
    r = retention.set_index("contrast").loc[contrasts]
    total = int(r.total_protein_groups.iloc[0])
    kept_global = r.pass_global_filter.to_numpy()
    rescued = r.rescued_by_contrast_filter.to_numpy()
    removed = total - kept_global - rescued
    ax.barh(yy, kept_global, color="#C9C9C9", height=0.55, zorder=3)
    ax.barh(yy, rescued, left=kept_global, color=accent, height=0.55, zorder=3)
    ax.barh(yy, removed, left=kept_global + rescued, color="#F0F0F0", height=0.55,
            zorder=3)
    for i in range(len(contrasts)):
        if rescued[i] >= 50:
            ax.annotate(f"+{rescued[i]}", (kept_global[i] + rescued[i] / 2, yy[i]),
                        ha="center", va="center", fontsize=6.4, color="white",
                        fontweight="bold", zorder=4)
        else:
            ax.annotate(f"+{rescued[i]}", (kept_global[i] + rescued[i], yy[i]),
                        xytext=(3, 0), textcoords="offset points", va="center",
                        fontsize=6.4, color=accent, fontweight="bold", zorder=4)
    ax.set_yticks(yy); ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_ylim(-0.55, len(contrasts) + 0.45)
    ax.set_xlim(0, total)
    ax.set_xlabel("Protein groups")
    minor_x(ax)
    ax.set_title("Eligible for the comparison", fontsize=7.5, pad=4)
    panel(ax, "B", (-0.30, 1.11))
    for txt, col, fy in (("kept by both filters", "#9A9A9A", 0.965),
                         ("rescued by the contrast filter", accent, 0.895)):
        ax.add_patch(plt.Rectangle((0.035, fy - 0.020), 0.045, 0.040, color=col,
                                   transform=ax.transAxes, clip_on=False, lw=0))
        ax.text(0.095, fy, txt, transform=ax.transAxes, fontsize=6.4, va="center",
                color=col if col != "#9A9A9A" else grey)

    # ---- C: the refit also moves the estimates --------------------------- #
    ax = fig.add_subplot(gs[0, 2])
    _dotted_zero(ax, cfg)
    for i, cn in enumerate(contrasts):
        x = (refit[(refit.contrast == cn) & (refit.strategy == "original")]
             .set_index("protein_id").log2fc_refit)
        y = (refit[(refit.contrast == cn) & (refit.strategy == "coverage")]
             .set_index("protein_id").log2fc_refit)
        j = y.index.intersection(x.index)
        d = (y[j] - x[j]).to_numpy()
        d = d[np.isfinite(d)]
        q = np.percentile(d, [2.5, 25, 50, 75, 97.5])
        ax.plot([q[0], q[4]], [yy[i]] * 2, color=grey, lw=0.7, zorder=3)
        ax.plot([q[1], q[3]], [yy[i]] * 2, color=ink, lw=2.6, zorder=4,
                solid_capstyle="butt")
        ax.scatter([q[2]], [yy[i]], s=16, color="white", edgecolors=ink,
                   linewidths=0.8, zorder=5)
        ax.annotate(f"{q[2]:+.2f}", (q[2], yy[i]), xytext=(0, 8),
                    textcoords="offset points", ha="center", fontsize=6.4)
    ax.set_yticks(yy); ax.set_yticklabels(labels, fontsize=7.5)
    ax.set_ylim(-0.55, len(contrasts) + 0.45)
    ax.set_xlabel("Change in log$_2$ fold change")
    minor_x(ax)
    ax.set_title("Estimates, not just hit counts", fontsize=7.5, pad=4)
    panel(ax, "C", (-0.30, 1.11))

    headline(fig, "Filtering and refitting, not the multiple-testing correction, "
                  "remove almost all of the reported differences")
    save(fig, out, "F3_differential", cfg,
         "**Consequences of the filtering and modelling choices for the reported "
         "results.** (**A**) proteins at q < 0.05 on a logarithmic axis. Circles are "
         "ProteoFlux's own model with its original fold changes and p-values, open for "
         "the published result over all 3582 protein groups and filled after the "
         "contrast-specific $\\geq$3/5 filter with Benjamini-Hochberg re-applied inside "
         "that testing universe. Squares are the refit, in which normalisation, "
         "`lc_conmed` imputation and the limma fit were redone on the contrast's own ten "
         "runs using ProteoFlux v1.10.4's code, open without a protein filter and filled "
         "with it. The two tracks are different models and are not joined; the step "
         "within each track is attributable to filtering alone. Counts of 0 are drawn at "
         "the axis minimum. (**B**) protein groups eligible for each comparison: grey, "
         "retained by both the global and the contrast-specific filter; green, admitted "
         "only by the contrast-specific filter because the condition that blocked them "
         "is not part of that contrast; pale, below $\\geq$3/5 in a condition the "
         "contrast does test. (**C**) the refit also changes the estimates: the "
         "distribution over all tested proteins of the change in log$_2$ fold change "
         "between the refit without and with the filter, as median, interquartile range "
         "and 2.5-97.5 percentiles, labelled with the median. Removing a protein, "
         "re-correcting a q-value and refitting a model are distinct events and are "
         "never combined in one panel.", man)


# --------------------------------------------------------------------------- #
# INTERACTIVE COMPANION                                                        #
#                                                                              #
# An exploration tool, not a figure of record: a thesis or a paper takes the   #
# static S5. It is built from the same table, the same config thresholds and   #
# the same condition colours as S5, so the two cannot disagree about which     #
# proteins were tested or which are significant; a test asserts that.          #
# --------------------------------------------------------------------------- #
def _interactive_rows(cfg, long, pfx, q_col):
    """Per panel: the drawn points, split into the three classes S5 uses."""
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg.get("log2fc_threshold", 1.0))
    out = {}
    for cn in cfg["contrasts"]:
        up, down = pfx.contrast_conditions(cn)
        rows = long[long.contrast == cn]
        for s in sorted(set(rows.strategy)):
            t = rows[rows.strategy == s]
            if "retained" in t:
                t = t[t.retained.to_numpy().astype(bool)]
            fc = t.log2fc.to_numpy(dtype=float)
            q = t[q_col].to_numpy(dtype=float)
            hit = (q < thr) & (np.abs(fc) >= fcthr)
            out[(cn, s)] = {
                "table": t, "fc": fc, "q": q,
                "classes": [("not significant", ~hit, "#C4C4C4"),
                            (f"higher in {down}", hit & (fc < 0),
                             cfg["figures"]["condition_colors"][down]),
                            (f"higher in {up}", hit & (fc > 0),
                             cfg["figures"]["condition_colors"][up])],
            }
    return out


def s5_interactive_figure(cfg, long, master, pfx, q_col="q_recomputed",
                          strategies=("original", "coverage", "biology", "combined"),
                          published_only=False):
    """The 3x4 grid as a plotly figure. No file IO, so tests can check it.

    `published_only` draws ProteoFlux's delivered statistics throughout: the
    coordinates and the significance call are its own log2FC and q-value, and
    the filter changes only which proteins appear. Nothing is re-corrected, so
    the hover carries one q-value rather than two.
    """
    from plotly.subplots import make_subplots
    import plotly.graph_objects as go

    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg.get("log2fc_threshold", 1.0))
    contrasts = cfg["contrasts"]
    meta = master.set_index("protein_id")
    desc = meta["description"].astype(str).str.slice(0, 80) if "description" in meta else None

    panels = _interactive_rows(cfg, long, pfx, q_col)
    titles = [CONTRAST_LABEL[s] for s in strategies] + [""] * (len(contrasts) - 1) * len(strategies)
    fig = make_subplots(rows=len(contrasts), cols=len(strategies),
                        subplot_titles=titles, horizontal_spacing=0.035,
                        vertical_spacing=0.085)

    for r, cn in enumerate(contrasts, start=1):
        xs = np.concatenate([panels[(cn, s)]["fc"] for s in strategies])
        ys = np.concatenate([-np.log10(np.clip(panels[(cn, s)]["q"], 1e-300, None))
                             for s in strategies])
        xlim = float(np.ceil(np.nanmax(np.abs(xs)) * 2) / 2)
        ymax = float(np.ceil(np.nanmax(ys[np.isfinite(ys)])) * 1.16 + 0.5)

        for c, s in enumerate(strategies, start=1):
            p = panels[(cn, s)]
            t, fc, q = p["table"], p["fc"], p["q"]
            ids = t.protein_id.to_numpy()
            m = meta.reindex(ids)
            cd = np.column_stack([
                ids,
                m["gene_names"].astype(str).to_numpy() if "gene_names" in m else ids,
                desc.reindex(ids).to_numpy() if desc is not None else [""] * len(ids),
                m["observed_WT"].to_numpy(), m["observed_A"].to_numpy(),
                m["observed_B"].to_numpy(),
                q, t.q_original.to_numpy() if "q_original" in t else q,
                np.where(m["biologically_excluded"].to_numpy(), "biologically excluded", ""),
            ])
            for name, sel, colour in p["classes"]:
                if not sel.any():
                    continue
                fig.add_trace(go.Scattergl(
                    x=fc[sel], y=-np.log10(np.clip(q[sel], 1e-300, None)),
                    mode="markers", name=name,
                    legendgroup=f"{cn}|{name}", legendgrouptitle_text=
                    cn.replace("_vs_", " vs ") if name.startswith("not") else None,
                    showlegend=(c == 1),
                    marker=dict(color=colour, size=4.5,
                                line=dict(width=0)),
                    customdata=cd[sel],
                    hovertemplate=(
                        "<b>%{customdata[0]}</b>  %{customdata[1]}<br>"
                        "%{customdata[2]}<br>"
                        "observed  WT %{customdata[3]}/5 &nbsp; A %{customdata[4]}/5"
                        " &nbsp; B %{customdata[5]}/5<br>"
                        "log2FC %{x:.2f} &nbsp; q %{customdata[6]:.2e}<br>"
                        "%{customdata[8]}<extra></extra>"
                        if published_only else
                        "<b>%{customdata[0]}</b>  %{customdata[1]}<br>"
                        "%{customdata[2]}<br>"
                        "observed  WT %{customdata[3]}/5 &nbsp; A %{customdata[4]}/5"
                        " &nbsp; B %{customdata[5]}/5<br>"
                        "log2FC %{x:.2f} &nbsp; q %{customdata[6]:.2e}"
                        " &nbsp; (as published %{customdata[7]:.2e})<br>"
                        "%{customdata[8]}<extra></extra>"),
                ), row=r, col=c)

            fig.add_hline(y=-np.log10(thr), line=dict(color=cfg["figures"]["annotation_red"],
                                                      width=1, dash="dash"), row=r, col=c)
            for v in (-fcthr, fcthr):
                fig.add_vline(x=v, line=dict(color=cfg["figures"]["annotation_red"],
                                             width=1, dash="dot"), row=r, col=c)
            fig.update_xaxes(range=[-xlim, xlim], row=r, col=c,
                             title_text="log2 fold change" if r == len(contrasts) else None)
            fig.update_yaxes(range=[-0.6, ymax], row=r, col=c,
                             title_text=(f"{cn.replace('_vs_', ' vs ')}<br>q-value [−log10]"
                                         if c == 1 else None))
            fig.add_annotation(
                x=0.02, y=0.98, xref=f"x{'' if r*c == 1 else (r-1)*len(strategies)+c} domain",
                yref=f"y{'' if r*c == 1 else (r-1)*len(strategies)+c} domain",
                text=f"<b>{int(sum(s_.sum() for _, s_, _ in p['classes'][1:]))}</b> significant"
                     f"<br>{len(fc)} tested",
                showarrow=False, align="left", xanchor="left", yanchor="top",
                font=dict(size=10), bgcolor="rgba(255,255,255,0.85)")

    fig.update_layout(
        template="simple_white", width=1500, height=1150,
        margin=dict(l=90, r=230, t=90, b=70),
        font=dict(family="Arial, Helvetica, Liberation Sans, sans-serif", size=12),
        hoverlabel=dict(font_size=12, align="left"),
        legend=dict(groupclick="toggleitem", tracegroupgap=14, itemsizing="constant"),
        title=dict(text=(
            "ProteoFlux / Biozentrum volcanoes &mdash; which published results survive "
            "each filter<br><span style='font-size:12px;color:#5A5A5A'>"
            "Fold changes and q-values are ProteoFlux's own throughout; nothing is "
            "recomputed. The filter changes only which proteins are shown.</span>"
            if published_only else
            "S5 &middot; contrast-specific filtering of the published ProteoFlux "
            "results, same model &mdash; interactive companion"),
            x=0.01, xanchor="left", font=dict(size=15)),
    )
    for a in fig.layout.annotations:
        if a.text in [CONTRAST_LABEL[s] for s in strategies]:
            a.font.size = 13
    return fig


def biozentrum_volcano_interactive(cfg, out, long, master, pfx):
    """ProteoFlux's delivered statistics only, filter by filter.

    The question this answers is "which of the published results would survive
    each coverage rule", so every coordinate and every significance call is
    ProteoFlux's own. No Benjamini-Hochberg is re-applied and no model is
    refitted, which is why the counts here exceed those in S5: S5 re-corrects
    within each smaller testing universe, this does not.
    """
    fig = s5_interactive_figure(cfg, long, master, pfx, q_col="q_original",
                                published_only=True)
    path = out / "proteoflux_biozentrum_volcano_filter_comparison.html"
    fig.write_html(str(path), include_plotlyjs=True, full_html=True,
                   config={"displaylogo": False, "scrollZoom": True,
                           "toImageButtonOptions": {"format": "png", "scale": 3}})
    print(f"  {path.name}: {path.stat().st_size / 1e6:.1f} MB "
          "(offline, ProteoFlux values only)")
    return path


def s5_interactive(cfg, out, long, master, pfx):
    """Write the self-contained HTML companion to S5."""
    fig = s5_interactive_figure(cfg, long, master, pfx)
    path = out / "S5_filtered_volcano_grid.html"
    fig.write_html(str(path), include_plotlyjs=True, full_html=True,
                   config={"displaylogo": False, "scrollZoom": True,
                           "toImageButtonOptions": {"format": "png", "scale": 3}})
    mb = path.stat().st_size / 1e6
    print(f"  S5_filtered_volcano_grid.html: {mb:.1f} MB (offline, plotly.js embedded)")
    return path


# --------------------------------------------------------------------------- #
# THE 2 x 2 (stage 7)                                                          #
#                                                                              #
# Three questions: does the normalisation reference move the scale (T1), does  #
# it move the estimates and does the model (T2), and what does either do to    #
# the reported findings (T3).                                                  #
#                                                                              #
# Evidence class is not a condition, so it never takes a condition hue. The    #
# well-measured class is drawn grey because it is the reference population,    #
# not the finding; the two sparse classes carry the project's coverage accent. #
# --------------------------------------------------------------------------- #
EV_ORDER = ["both >=3/5", "1-2/5 in one", "0/5 in one"]
EV_STYLE = {"both >=3/5": ("#9A9A9A", "o", True),
            "1-2/5 in one": ("#CC79A7", "o", False),
            "0/5 in one": ("#009E73", "D", True)}
# labels come from pfx.TWO_BY_TWO so the figures cannot drift from the tables


def t1_normalisation(cfg, out, man, offs, fcshift):
    """Q: does the normalisation reference move the scale, and for whom?"""
    cc = cfg["figures"]["condition_colors"]
    grey = cfg["figures"]["neutral"]
    conds = cfg["conditions"]
    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 72 * MM), width_ratios=[1.5, 1])

    ax = axes[0]
    o = offs.copy()
    o["_k"] = [conds.index(c) for c in o.condition]
    o = o.sort_values(["_k", "sample"]).reset_index(drop=True)
    y = np.arange(len(o))[::-1]
    for i, r in o.iterrows():
        ax.annotate("", xy=(r.offset_cc, y[i]), xytext=(r.offset_all, y[i]),
                    arrowprops=dict(arrowstyle="-|>,head_width=0.11,head_length=0.26",
                                    color=cc[r.condition], lw=0.8, shrinkA=1.5, shrinkB=0))
    ax.scatter(o.offset_all, y, s=13, marker="o", facecolors="white",
               edgecolors=[cc[c] for c in o.condition], linewidths=0.8, zorder=4)
    ax.set_yticks(y); ax.set_yticklabels(o["sample"], fontsize=5.8)
    ax.set_ylim(-0.8, len(o) - 0.2)
    ax.set_xlabel("Normalisation offset [log$_2$]")
    ax.set_ylabel("MS run")
    minor_x(ax)
    for c in conds:
        yy = y[o.condition.to_numpy() == c]
        ax.text(1.005, (yy.min() + yy.max()) / 2, c, color=cc[c], fontsize=7.5,
                va="center", ha="left", transform=mtransforms.blended_transform_factory(
                    ax.transAxes, ax.transData))
    ax.text(0.985, 0.97, "\u25cb  all-observed reference\n"
                         "\u2192  complete-case reference",
            transform=ax.transAxes, fontsize=6.2, color=grey, va="top", ha="right",
            linespacing=1.6)
    panel(ax, "A", (-0.155, 1.10))

    ax = axes[1]
    t = fcshift.set_index("contrast").loc[cfg["contrasts"]]
    yy = np.arange(len(t))[::-1]
    ax.axvline(0, color=cfg["figures"]["annotation_red"], lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.barh(yy, t.median_dlog2fc_cc_minus_all, height=0.42, color="#2B2B2B", zorder=3)
    for i, (cn, r) in enumerate(t.iterrows()):
        v = r.median_dlog2fc_cc_minus_all
        ax.annotate(f"{v:+.2f}", (v, yy[i]), xytext=(0, 9),
                    textcoords="offset points", fontsize=6.4, va="bottom",
                    ha="center", fontweight="bold")
        ax.annotate(f"{int(r['n_abs_shift_gt_0.1'])}/{int(r.n)} move >0.1",
                    (0, yy[i]), xytext=(4 if v > 0 else -4, -10),
                    textcoords="offset points", fontsize=5.8, color=grey,
                    ha="left" if v > 0 else "right", va="top")
    ax.set_yticks(yy)
    ax.set_yticklabels([c.replace("_vs_", " vs ") for c in t.index], fontsize=7.5)
    ax.set_ylim(-0.6, len(t) - 0.4)
    ax.set_xlabel("Median shift in log$_2$ fold change")
    lo, hi = ax.get_xlim()
    ax.set_xlim(lo - 0.02, hi + 0.06)
    minor_x(ax)
    panel(ax, "B", (-0.30, 1.10))

    headline(fig, "The common reference raises condition A's offsets and shifts its "
                  "fold changes; B vs WT is unaffected")
    fig.subplots_adjust(left=0.090, right=0.955, top=0.845, bottom=0.115, wspace=0.40)
    save(fig, out, "T1_normalisation_reference", cfg,
         "**Effect of the normalisation reference.** (**A**) per-run median-equalisation "
         "offset. The open circle is ProteoFlux's `median_equalization`, estimated from "
         "every observed cell in that run and used by analyses A and C; the arrow head is "
         "`median_equalization_intersection`, estimated from the 2117 proteins measured in "
         "all 15 runs and used by B and D. Arrows are coloured by condition. Condition A's "
         "runs move furthest and in the same direction, run 008 by 1.04 log$_2$. "
         "(**B**) the median shift each contrast's log$_2$ fold change takes as a result, "
         "with the number of protein groups moving by more than 0.1. A shift is a change "
         "in the reference against which abundance is expressed; it is not evidence about "
         "which reference is correct.", man)


def t2_foldchange_agreement(cfg, out, man, integrated, pfx22,
                            pairs=(("all_impute", "cc_impute"),
                                   ("all_impute", "all_proda"),
                                   ("cc_impute", "cc_proda"))):
    """Q: where do the four analyses disagree about the size of an effect?"""
    grey = cfg["figures"]["neutral"]
    red = cfg["figures"]["annotation_red"]
    fig, axes = plt.subplots(1, len(pairs), figsize=(fw(cfg), 70 * MM))
    t = integrated[integrated.contrast == "A_vs_WT"]
    lim = 0.0
    for x, y in pairs:
        v = np.concatenate([t[f"log2fc_{x}"].to_numpy(float),
                            t[f"log2fc_{y}"].to_numpy(float)])
        v = v[np.isfinite(v)]
        lim = max(lim, float(np.ceil(np.nanmax(np.abs(v)))))
    for k, (x, y) in enumerate(pairs):
        ax = axes[k]
        ax.plot([-lim, lim], [-lim, lim], color=red, lw=0.7, ls=(0, (3, 2)), zorder=2)
        for ev in EV_ORDER:
            s = t[t.evidence == ev]
            colour, marker, filled = EV_STYLE[ev]
            ms, alpha, z = {EV_ORDER[0]: (2.6, 0.9, 4),
                            EV_ORDER[1]: (2.0, 0.45, 3),
                            EV_ORDER[2]: (2.6, 0.85, 5)}[ev]
            ax.plot(s[f"log2fc_{x}"], s[f"log2fc_{y}"], ls="none", marker=marker,
                    ms=ms, mfc=colour if filled else "none", mec=colour,
                    mew=0.5, alpha=alpha, rasterized=True, zorder=z,
                    label=ev.replace(">=", "$\\geq$") if k == 0 else None)
        # a 0.5 log2 systematic shift is invisible on a +/-10 axis, so draw it:
        # the solid line is identity displaced by the median difference.
        dx = t[f"log2fc_{x}"].to_numpy(float)
        dy = t[f"log2fc_{y}"].to_numpy(float)
        fin = np.isfinite(dx) & np.isfinite(dy)
        med = float(np.median(dy[fin] - dx[fin]))
        ax.plot([-lim, lim], [-lim + med, lim + med], color="#2B2B2B", lw=0.8,
                zorder=2.5)
        shown = 0.0 if abs(med) < 0.005 else med
        ax.text(0.97, 0.045, f"median {shown:+.2f}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=6.4, fontweight="bold")
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        dx_, dy_ = pfx22.tbt_display(x), pfx22.tbt_display(y)
        ax.set_xlabel(f"log$_2$FC, {dx_}")
        ax.set_ylabel(f"log$_2$FC, {dy_}")
        same_model = (pfx22.TWO_BY_TWO[x]["model"] == pfx22.TWO_BY_TWO[y]["model"])
        ax.set_title(f"{dx_}  vs  {dy_}\n" + ("normalisation" if same_model else "model"),
                     fontsize=7.0, pad=4)
        minor_x(ax); minor_y(ax)
        panel(ax, "ABC"[k], (-0.30, 1.13))
    axes[0].legend(loc="upper left", fontsize=6.0, handletextpad=0.4,
                   borderpad=0.2, labelspacing=0.3)
    headline(fig, "Normalisation moves the well-measured estimates; the model moves "
                  "only the sparsely measured ones")
    fig.text(0.013, 0.030, "A vs WT, all 3582 protein groups, no filtering. Dashed line "
                           "is identity; solid line is identity displaced by the median "
                           "difference.\nMarker encodes the measurement evidence for this "
                           "contrast, counted before imputation.",
             fontsize=6.2, color=grey, linespacing=1.5)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.80, bottom=0.235, wspace=0.40)
    save(fig, out, "T2_foldchange_agreement", cfg,
         "**Fold-change agreement, A vs WT.** Each point is one protein group; the dashed "
         "line is identity and the solid line is identity displaced by the median difference, which a half-log$_2$ shift would otherwise be too small to see on this range. (**A**) the two limma analyses, which differ only in the "
         "normalisation reference: estimates move off the identity line together, by a "
         "median 0.46 log$_2$. (**B**) original normalisation under limma against proDA "
         "and (**C**) common-reference normalisation under limma against proDA: both "
         "models agree closely for proteins measured at least three times in each "
         "condition and diverge by several log$_2$ units for proteins absent from one "
         "condition, where `lc_conmed` supplies a value near the detection limit and "
         "proDA instead widens the uncertainty. Marker encodes that evidence and is "
         "annotation only - no protein was filtered. Axes are shared and square so that "
         "distance from the identity line is comparable across panels.", man)


def t3_significance_composition(cfg, out, man, integrated, counts, pfx22):
    """Q: what is each analysis's hit list actually made of?"""
    grey = cfg["figures"]["neutral"]
    contrasts = cfg["contrasts"]
    have = [k for k in pfx22.TBT_ORDER if f"significant_{k}" in integrated]
    fig, axes = plt.subplots(1, len(contrasts), figsize=(fw(cfg), 74 * MM),
                             sharey=True, sharex=True)
    # one scale for every panel, so bar lengths are comparable across contrasts
    xmax = max(int(integrated[integrated.contrast == cn][f"significant_{k}"].sum())
               for cn in contrasts for k in have) * 1.25
    # and the headline is read off the data, never asserted
    fr = [100 * (t[f"significant_{k}"] & (t.evidence != EV_ORDER[0])).sum()
          / max(1, int(t[f"significant_{k}"].sum()))
          for cn in contrasts
          for t in [integrated[integrated.contrast == cn]]
          for k in have if pfx22.TWO_BY_TWO[k]["model"].startswith("lc_conmed")
          and int(t[f"significant_{k}"].sum())]
    for i, cn in enumerate(contrasts):
        ax = axes[i]
        t = integrated[integrated.contrast == cn]
        yy = np.arange(len(have))[::-1]
        left = np.zeros(len(have))
        for ev in EV_ORDER:
            vals = np.array([int((t[f"significant_{k}"] & (t.evidence == ev)).sum())
                             for k in have], dtype=float)
            colour, _, filled = EV_STYLE[ev]
            ax.barh(yy, vals, left=left, height=0.58, color=colour,
                    edgecolor="white", linewidth=0.4, zorder=3,
                    label=ev.replace(">=", "$\\geq$") if i == 0 else None)
            left += vals
        for k, v in zip(yy, left):
            ax.annotate(f"{int(v)}", (v, k), xytext=(4, 0), textcoords="offset points",
                        va="center", fontsize=6.4, fontweight="bold")
        ax.set_yticks(yy)
        ax.set_yticklabels([pfx22.tbt_display(k) for k in have], fontsize=7.0)
        ax.set_ylim(-0.6, len(have) - 0.4)
        ax.set_xlim(0, xmax)
        ax.set_xlabel("Proteins at q < 0.05")
        ax.set_title(cn.replace("_vs_", " vs "), fontsize=7.5, pad=4)
        minor_x(ax)
        panel(ax, "ABC"[i], (-0.42 if i == 0 else -0.14, 1.13))
    axes[0].legend(loc="lower right", fontsize=6.0, title="measurement evidence",
                   title_fontsize=6.0, handletextpad=0.5, borderpad=0.3,
                   labelspacing=0.3)
    headline(fig, f"Between {min(fr):.0f}% and {max(fr):.0f}% of each limma hit list "
                  "rests on proteins measured at most twice in one condition")
    fig.text(0.013, 0.030,
             "Bars are split by the measurement evidence for that contrast, counted on "
             "observed values before imputation.\nNo protein was filtered out of any "
             "analysis: every bar uses the same 3582 groups, the same q < 0.05 threshold "
             "and the same x scale.", fontsize=6.2, color=grey, linespacing=1.5)
    fig.subplots_adjust(left=0.135, right=0.985, top=0.80, bottom=0.225, wspace=0.10)
    save(fig, out, "T3_significance_composition", cfg,
         "**What each hit list is made of.** Significant protein groups at q < 0.05 in "
         "each of the four analyses, split by how well the protein was actually measured "
         "in the two conditions being compared: at least three of five observed values in "
         "both, one or two in one of them, or none in one of them. The split is an "
         "annotation computed from `layers['raw']`; no protein was excluded from any "
         "analysis, and all four tested the same 3582 groups. The two limma analyses draw "
         "a large part of their hit lists from proteins with no measurement in one "
         "condition, where the reported fold change is a property of the imputation; the "
         "two proDA analyses report almost only well-measured proteins. This is a "
         "difference in what the models do with missing data, not evidence that either is "
         "correct.", man)


# --------------------------------------------------------------------------- #
# 2 x 2 INTERACTIVE SUMMARY                                                    #
#                                                                              #
# One self-contained page carrying the whole comparison, for showing to people #
# rather than printing. Built from the same tables as T1-T3 and the report, so #
# it cannot drift from them; a test checks every count against those tables.   #
# The static figures remain the ones of record.                                #
# --------------------------------------------------------------------------- #
def _tbt_head(pfx22, k):
    d = pfx22.TWO_BY_TWO[k]
    return (f"{d['display'].replace(chr(0xb7), ' &middot; ')}"
            f"<br><span style='font-weight:400;color:#5A5A5A'>"
            f"{d['norm']} reference, {d['model']}</span>")


def _tbt_counts_fig(cfg, counts, have, pfx22):
    import plotly.graph_objects as go
    thr = float(cfg["qvalue_threshold"])
    fig = go.Figure()
    for k in have:
        s = counts[counts.analysis == k].set_index("contrast").reindex(cfg["contrasts"])
        fig.add_trace(go.Bar(
            x=[c.replace("_vs_", " vs ") for c in s.index],
            y=s.significant_q, name=pfx22.tbt_display(k),
            marker_color="#2B2B2B" if pfx22.TWO_BY_TWO[k]["model"].startswith("lc_")
            else "#009E73",
            marker_pattern_shape="" if pfx22.TWO_BY_TWO[k]["matrix"] == "all" else "/",
            customdata=np.column_stack([s.n_tested, s.significant_q_and_fc,
                                        s.n_not_estimable]),
            hovertemplate=("<b>%{x} &mdash; " + pfx22.tbt_display(k) + "</b><br>"
                           f"q &lt; {thr}: %{{y}}<br>"
                           "and |log2FC| &ge; 1: %{customdata[1]}<br>"
                           "tested: %{customdata[0]}<br>"
                           "not estimable: %{customdata[2]}<extra></extra>")))
    fig.update_layout(barmode="group", template="simple_white", height=380,
                      margin=dict(l=70, r=30, t=30, b=55),
                      yaxis_title=f"Proteins at q &lt; {thr}",
                      legend=dict(orientation="h", y=1.1, x=0),
                      font=dict(family="Arial, Helvetica, sans-serif", size=13))
    return fig


def _tbt_scatter_fig(cfg, integrated, pairs, pfx22):
    from plotly.subplots import make_subplots
    import plotly.graph_objects as go
    t = integrated[integrated.contrast == "A_vs_WT"]
    lim = float(np.ceil(np.nanmax(np.abs(np.concatenate(
        [t[f"log2fc_{k}"].to_numpy(float) for x, y in pairs for k in (x, y)])))))
    fig = make_subplots(rows=1, cols=len(pairs), horizontal_spacing=0.06,
                        subplot_titles=[f"{pfx22.tbt_display(x)} vs "
                                        f"{pfx22.tbt_display(y)}" for x, y in pairs])
    for i, (x, y) in enumerate(pairs, start=1):
        for ev in EV_ORDER:
            s = t[t.evidence == ev]
            colour = EV_STYLE[ev][0]
            fig.add_trace(go.Scattergl(
                x=s[f"log2fc_{x}"], y=s[f"log2fc_{y}"], mode="markers",
                name=ev.replace(">=", "≥"), legendgroup=ev,
                showlegend=(i == 1),
                marker=dict(color=colour, size=4.5, line=dict(width=0)),
                customdata=np.column_stack([
                    s.protein_id, s.gene_names.astype(str),
                    s[f"q_{x}"], s[f"q_{y}"],
                    s.observed_WT, s.observed_A, s.observed_B]),
                hovertemplate=("<b>%{customdata[0]}</b> %{customdata[1]}<br>"
                               f"log2FC {pfx22.tbt_display(x)} %{{x:.2f}} &nbsp; "
                               f"q %{{customdata[2]:.2e}}<br>"
                               f"log2FC {pfx22.tbt_display(y)} %{{y:.2f}} &nbsp; "
                               f"q %{{customdata[3]:.2e}}<br>"
                               "observed WT %{customdata[4]}/5 A %{customdata[5]}/5 "
                               "B %{customdata[6]}/5<extra></extra>")),
                row=1, col=i)
        fig.add_trace(go.Scattergl(x=[-lim, lim], y=[-lim, lim], mode="lines",
                                   line=dict(color="#B02418", width=1, dash="dash"),
                                   showlegend=False, hoverinfo="skip"), row=1, col=i)
        fig.update_xaxes(range=[-lim, lim],
                         title_text=f"log2FC, {pfx22.tbt_display(x)}", row=1, col=i)
        fig.update_yaxes(range=[-lim, lim],
                         title_text=f"log2FC, {pfx22.tbt_display(y)}", row=1, col=i,
                         scaleanchor=f"x{i if i > 1 else ''}", scaleratio=1)
    fig.update_layout(template="simple_white", height=430,
                      margin=dict(l=70, r=30, t=50, b=55),
                      legend=dict(orientation="h", y=1.14, x=0),
                      font=dict(family="Arial, Helvetica, sans-serif", size=13))
    return fig


def _tbt_composition_fig(cfg, integrated, have, pfx22):
    from plotly.subplots import make_subplots
    import plotly.graph_objects as go
    fig = make_subplots(rows=1, cols=len(cfg["contrasts"]), shared_yaxes=True,
                        horizontal_spacing=0.03,
                        subplot_titles=[c.replace("_vs_", " vs ")
                                        for c in cfg["contrasts"]])
    for i, cn in enumerate(cfg["contrasts"], start=1):
        t = integrated[integrated.contrast == cn]
        for ev in EV_ORDER:
            vals = [int((t[f"significant_{k}"] & (t.evidence == ev)).sum())
                    for k in have]
            fig.add_trace(go.Bar(
                y=have, x=vals, orientation="h", name=ev.replace(">=", "≥"),
                legendgroup=ev, showlegend=(i == 1),
                marker_color=EV_STYLE[ev][0],
                hovertemplate=("<b>%{y} &mdash; " + cn.replace("_vs_", " vs ") + "</b><br>"
                               + ev.replace(">=", "≥")
                               + ": %{x} proteins<extra></extra>")), row=1, col=i)
    fig.update_layout(barmode="stack", template="simple_white", height=330,
                      margin=dict(l=70, r=30, t=50, b=55),
                      legend=dict(orientation="h", y=1.2, x=0,
                                  title_text="measurement evidence  "),
                      font=dict(family="Arial, Helvetica, sans-serif", size=13))
    fig.update_yaxes(autorange="reversed")
    fig.update_xaxes(title_text="Proteins at q &lt; 0.05", matches="x")
    return fig


def _tbt_table(robust, have):
    cols = ["protein_id", "gene_names", "contrast", "observed_WT", "observed_A",
            "observed_B"] + [f"log2fc_{k}" for k in have] + ["biologically_excluded"]
    cols = [c for c in cols if c in robust.columns]
    head = "".join(f"<th>{c.replace('_', ' ')}</th>" for c in cols)
    rows = []
    for _, r in robust[cols].iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if c == "contrast":
                v = str(v).replace("_vs_", " vs ")
            elif isinstance(v, (float, np.floating)):
                v = f"{v:.2f}"
            elif isinstance(v, (bool, np.bool_)):
                v = "yes" if v else ""
            cells.append(f"<td>{v}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>"


def two_by_two_interactive(cfg, out, counts, integrated, robust, validation, pfx):
    """Write the one-page interactive summary of the 2 x 2."""
    have = [k for k in pfx.TBT_ORDER if f"significant_{k}" in integrated]
    pairs = [(x, y) for x, y in (("all_impute", "cc_impute"),
                                 ("all_impute", "all_proda"),
                                 ("cc_impute", "cc_proda"))
             if f"log2fc_{x}" in integrated and f"log2fc_{y}" in integrated]
    figs = [_tbt_counts_fig(cfg, counts, have, pfx),
            _tbt_scatter_fig(cfg, integrated, pairs, pfx),
            _tbt_composition_fig(cfg, integrated, have, pfx)]
    blocks = [f.to_html(include_plotlyjs=(i == 0), full_html=False,
                        config={"displaylogo": False})
              for i, f in enumerate(figs)]

    av = validation["baseline_vs_shipped"]
    v = validation.get("versions", {})
    thr = cfg["qvalue_threshold"]
    fcthr = cfg.get("log2fc_threshold", 1.0)
    counts_tbl = ["<table><thead><tr><th>contrast</th>"
                  + "".join(f"<th>{_tbt_head(pfx, k)}</th>" for k in have)
                  + "</tr></thead><tbody>"]
    for cn in cfg["contrasts"]:
        cells = []
        for k in have:
            r = counts[(counts.contrast == cn) & (counts.analysis == k)]
            cells.append(f"<td><b>{int(r.significant_q.iloc[0])}</b></td>")
        counts_tbl.append(f"<tr><td>{cn.replace('_vs_', ' vs ')}</td>"
                          + "".join(cells) + "</tr>")
    counts_tbl.append("</tbody></table>")

    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Normalisation x inference</title>
<style>
 :root {{ --ink:#2B2B2B; --muted:#5A5A5A; --rule:#E2E2E2; }}
 body {{ font-family: Arial, Helvetica, "Liberation Sans", sans-serif;
        color: var(--ink); background:#fff; margin:0 auto; max-width:1180px;
        padding: 28px 22px 60px; line-height:1.5; }}
 h1 {{ font-size:24px; margin:0 0 4px; }}
 h2 {{ font-size:17px; margin:34px 0 6px; padding-top:14px;
       border-top:1px solid var(--rule); }}
 p  {{ font-size:14px; max-width:78ch; }}
 .sub {{ color:var(--muted); font-size:13px; margin-top:0; }}
 .lead {{ font-size:15px; }}
 table {{ border-collapse:collapse; font-size:13px; margin:10px 0 4px; }}
 th,td {{ border-bottom:1px solid var(--rule); padding:5px 11px 5px 0;
          text-align:left; white-space:nowrap; }}
 th {{ font-weight:bold; color:var(--muted); font-weight:600; }}
 .note {{ color:var(--muted); font-size:12.5px; max-width:84ch; }}
 .box {{ background:#F7F7F7; padding:12px 16px; font-size:13px;
         margin:14px 0; }}
 code {{ background:#F0F0F0; padding:1px 4px; font-size:12.5px; }}
</style></head><body>

<h1>Normalisation reference &times; inference method</h1>
<p class="sub">A controlled 2&nbsp;&times;&nbsp;2 on the NS001 brusatol dataset &mdash;
 {validation['n_proteins']} protein groups, {validation['n_samples']} runs,
 three contrasts. Hover any point or bar for detail.</p>

<p class="lead">All four analyses use the same proteins, the same runs, the same
contrast directions and the same protein and sample order. They differ in two
things only: which proteins define the normalisation reference, and how missing
measurements are handled during inference. Nothing is filtered out of any
analysis.</p>

<div class="box">
<b>Controls.</b> <code>all&middot;impute</code> reproduces the delivered Biozentrum result to
max |&Delta;log2FC| = {av['max_abs_dlog2fc']:.1e} and max |&Delta;q| =
{av['max_abs_dq']:.1e}, with identical significant sets &mdash;
{', '.join(f"{n} ({c.replace('_vs_', ' vs ')})"
           for c, n in zip(av['contrast_order'], av['significant_reproduced']))}.
The common reference is the <b>{validation['n_complete_case_proteins']}</b>
proteins measured in all {validation['n_samples']} runs. A and C received the
same normalised matrix, B and D the same one, verified by checksum. Both
normalisations preserve all {validation['missing_cells']} missing cells.
</div>

<h2>1 &nbsp; The four results</h2>
<p>Proteins at q &lt; {thr}. The model axis moves these counts by a factor of
20 to 140; the normalisation axis moves them by about two.</p>
{''.join(counts_tbl)}
{blocks[0]}

<h2>2 &nbsp; Where the analyses disagree</h2>
<p>A vs WT. The dashed line is identity. Changing the <b>normalisation</b>
(left) moves the well-measured bulk off identity together. Changing the
<b>model</b> (middle, right) leaves well-measured proteins almost exactly on
identity and moves only those missing from a condition.</p>
{blocks[1]}

<h2>3 &nbsp; What each hit list is made of</h2>
<p>The same significant proteins, split by how well each was actually measured
in the two conditions being compared. The split is an annotation computed from
the pre-imputation values; it filtered nothing.</p>
{blocks[2]}

<h2>4 &nbsp; What survives all four analyses</h2>
<p>Significant at q &lt; {thr} in every analysis, same direction everywhere,
|log2FC| &ge; {fcthr:g} everywhere, and at least three observed values in each
condition of the contrast.</p>
{_tbt_table(robust, have)}
<p class="note">Every proDA hit is also a limma hit, in all six contrast
&times; normalisation combinations, so proDA's list is a strict subset rather
than a competing one.</p>

<h2>Method and limits</h2>
<p class="note">
ProteoFlux {v.get('proteoflux', '1.10.4')} (pinned checkout) for normalisation,
<code>lc_conmed</code> imputation and the limma fit;
proDA {v.get('proDA', '?')} on R {v.get('R', '?')} for the missingness-aware fit.
Benjamini&ndash;Hochberg per contrast over all {validation['n_proteins']}
proteins. <code>lc_conmed</code> seed 42.
<br><br>
No normalisation can be shown correct from these data: every method removes a
per-sample location term by construction. The original estimates it from each
run's own detected set, the common reference from proteins detected everywhere,
and choosing between them moves A vs WT fold changes by about half a log2 unit.
Deciding it needs an orthogonal measure of total protein per parasite. Nor does
agreement between the four analyses establish biological truth &mdash; they
share the same underlying measurements.
</p>
</body></html>"""
    path = out / "two_by_two.html"
    path.write_text(html)
    print(f"  two_by_two.html: {path.stat().st_size / 1e6:.1f} MB "
          "(offline, plotly.js embedded)")
    return path
