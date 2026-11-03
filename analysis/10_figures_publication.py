#!/usr/bin/env python3
"""Publication-standard revisions of the four core figures.

Writes results/figures_publication/ (figR1-R4). The historical figures
(fig01-17) are left untouched and still regenerate from scripts 03, 05 and 09.

What changed and why, in one line each:

  R1  missingness   one panel instead of two; the secondary intensity axis and the
                    "worst run" callout are gone. Missingness is the only variable.
  R2  intensities   all three stages drawn the same way (boxplots) so the
                    preprocessing sequence can be read off directly; imputed values
                    pooled per condition rather than mixed into the per-run panels.
  R3  correlation   one heatmap, not two. The old pair of panels differed in BOTH
                    protein universe (2167-3247 proteins, varying per pair) and
                    imputation, so it could not isolate the effect of imputation.
                    This version fixes the universe at the proteins observed in all
                    15 runs, so nothing is imputed and every cell uses the same
                    proteins.
  R4  volcano       observation coverage moves off the condition hues onto an
                    achromatic ramp, so blue and amber mean condition and nothing
                    else. In-plot counts, arrows and sentences removed; axes shared
                    across contrasts; nothing clipped.

Terminology: ProteoFlux's `layers['raw']` holds filtered, censored and rolled-up
protein quantities, not instrument-level measurements, so it is called
"rolled-up protein quantity" throughout rather than "raw intensity".
"""
from __future__ import annotations

import sys
import warnings

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import pfqc
from pfstyle import MM, fw, minor_x, minor_y, panel, save, style, zero_based

COV_ORDER = ["both_ge3", "weaker_12", "one_zero"]


def coverage_class(min_observed: np.ndarray) -> np.ndarray:
    """Ordered coverage class from the SMALLER of the two per-condition counts.

    The workbook's `Observed_<contrast>` column is the maximum of the two sides
    and would hide the weaker one, so it is deliberately not used.
    """
    out = np.empty(len(min_observed), dtype=object)
    out[min_observed >= 3] = "both_ge3"
    out[(min_observed >= 1) & (min_observed <= 2)] = "weaker_12"
    out[min_observed == 0] = "one_zero"
    return out


def condition_blocks(cond, order):
    """Yield (start, stop, condition) for each contiguous run of one condition."""
    start = 0
    for k in range(1, len(order) + 1):
        if k == len(order) or cond[order[k]] != cond[order[start]]:
            yield start, k - 1, cond[order[start]]
            start = k


def block_labels(ax, cond, order, cc, y=1.02):
    for s, e, c in condition_blocks(cond, order):
        ax.text((s + e) / 2, y, c, transform=ax.get_xaxis_transform(),
                ha="center", va="bottom", fontsize=7, color=cc[c])


def run_axis(ax, names, order):
    ax.set_xticks(np.arange(len(order)))
    ax.set_xticklabels([names[i] for i in order], rotation=90, fontsize=6)
    ax.set_xlim(-0.8, len(order) - 0.2)
    ax.set_xlabel("MS run")


# --------------------------------------------------------------------------- #
def figR1_missingness(a, cfg, out, man):
    """Q: how much is missing per run and condition, and how deep did each run go?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfqc.matrices(a)
    raw, ln = m["raw"], m["lognorm"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    pct = 100 * np.isnan(raw).mean(axis=1)
    med = np.array([np.nanmedian(ln[i]) for i in range(a.n_obs)])   # observed cells only
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    x = np.arange(len(order))
    ymax = 45

    fig = plt.figure(figsize=(fw(cfg), 74 * MM))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.6, 1], height_ratios=[1, 1],
                          left=0.075, right=0.985, top=0.90, bottom=0.14,
                          hspace=0.34, wspace=0.30)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_c = fig.add_subplot(gs[1, 0], sharex=ax_a)
    ax_b = fig.add_subplot(gs[:, 1])

    # A - missingness per run
    ax_a.bar(x, pct[order], width=0.72, color=[cc[cond[i]] for i in order], linewidth=0)
    ax_a.set_ylabel("Missing values [%]")
    zero_based(ax_a, ymax)
    ax_a.set_xlim(-0.8, len(order) - 0.2)
    ax_a.tick_params(labelbottom=False)
    block_labels(ax_a, cond, order, cc)
    panel(ax_a, "A", (-0.105, 1.18))

    # C - how deep each run went, on its own axis rather than squeezed onto A's
    for k, i in enumerate(order):
        ax_c.plot(k, med[i], ls="none", marker="o", ms=4.2, mfc=cc[cond[i]],
                  mec="white", mew=0.5)
    ax_c.set_ylabel("Median protein\nquantity [log2]")
    ax_c.set_ylim(15, 19)
    minor_y(ax_c)
    run_axis(ax_c, names, order)
    panel(ax_c, "C", (-0.105, 1.12))

    # B - every replicate per condition, with the median; no bar, no error bar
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
    zero_based(ax_b, ymax)
    panel(ax_b, "B", (-0.30, 1.08))

    save(fig, out, "figR1_missingness",
         cfg,
         "**Missing values and depth per MS run.** (A) percentage of the 3582 protein groups "
         "with no quantity in `layers['raw']` (filtered, censored, rolled-up protein "
         "quantities), per run, grouped by condition. (B) the same values per condition, "
         "every replicate shown with the condition median as a bar; no mean or error bar is "
         "drawn, so the spread is the data rather than a summary of it. (C) the median "
         "`log2` protein quantity of each run before normalisation, over measured cells only "
         "- a depth measure that falls where missingness rises, most clearly for run 008. "
         "Panels A and C share a run axis so the two can be read together. Every missing "
         "value in A was filled by `lc_conmed` imputation in the matrix ProteoFlux fitted. "
         "Whether condition A's excess reflects reduced abundance or reduced sensitivity is "
         "not determined by these data.", man)


def figR2_intensities(a, cfg, out, man):
    """Q: what do the preprocessing stages do, and where do imputed values sit?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfqc.matrices(a)
    imp = pfqc.imputation_mask(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    ylim = (8, 25)

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 62 * MM),
                             width_ratios=[1.25, 1.25, 1])

    def box(ax, data, colours, positions, width=0.6):
        bp = ax.boxplot(data, positions=positions, widths=width, showfliers=False,
                        patch_artist=True, whis=(5, 95))
        for p, col in zip(bp["boxes"], colours):
            p.set(facecolor=col, edgecolor="black", linewidth=0.5)
        for key in ("whiskers", "caps"):
            for ln in bp[key]:
                ln.set(color="black", linewidth=0.6)
        for ln in bp["medians"]:
            ln.set(color="white", linewidth=0.9)
        return bp

    for ax, mat, title, letter in [
            (axes[0], m["lognorm"], "Before normalisation", "A"),
            (axes[1], m["normalized"], "After normalisation", "B")]:
        box(ax, [mat[i][np.isfinite(mat[i])] for i in order],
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
    bp = box(ax, data, cols, pos, width=0.62)
    for j in (1, 3, 5):                      # imputed boxes: white fill, condition edge
        bp["boxes"][j].set(edgecolor=cc[conds[j // 2]], linewidth=0.8)
        bp["medians"][j].set(color=cc[conds[j // 2]])
    ax.set_xticks(ticks)
    ax.set_xticklabels(conds, fontsize=7)
    ax.set_xlabel("Condition")
    ax.set_xlim(-0.8, 2 * len(conds) - 0.5)
    ax.set_ylim(*ylim)
    minor_y(ax)
    ax.set_title("Analysis matrix", fontsize=7.5, loc="left", pad=10)
    # direct labels on the first pair rather than a legend box, offset so neither
    # sits over a box
    ax.text(pos[0] - 0.32, np.percentile(data[0], 95) + 0.4, "measured", ha="left",
            va="bottom", fontsize=6)
    ax.text(pos[1], np.percentile(data[1], 5) - 0.5, "imputed", ha="center",
            va="top", fontsize=6)
    panel(ax, "C", (-0.28, 1.20))
    fig.subplots_adjust(left=0.075, right=0.99, top=0.84, bottom=0.26, wspace=0.30)
    save(fig, out, "figR2_intensity_distributions", cfg,
         "**Protein quantity distributions through preprocessing.** (A) `layers['lognorm']`, "
         "log2 of the filtered, censored, rolled-up protein quantities, before normalisation. "
         "(B) `layers['normalized']`, after ProteoFlux's median equalisation, which is a "
         "single additive shift per run. (C) the analysis matrix `X`, with measured and "
         "`lc_conmed`-imputed values separated and pooled within each condition. A and B use "
         "measured values only (46613 of 53730 cells). Boxes are median and interquartile "
         "range, whiskers the 5th-95th percentiles. Equalising the medians makes runs "
         "comparable on this scale but does not by itself make them equally reliable: each "
         "run's reference is its own observed set, which differs between runs.", man)


def figR3_correlation(a, cfg, out, man):
    """Q: do runs resemble each other by condition, on measured values alone?"""
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfqc.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    fixed = pfqc.complete_case_mask(a)          # one universe for every cell
    n = a.n_obs
    Cfull = np.corrcoef(m["normalized"][:, fixed])
    C = Cfull[np.ix_(order, order)]
    off = C[np.triu_indices(n, 1)]
    vmin = np.floor(off.min() * 50) / 50
    vmax = np.ceil(off.max() * 50) / 50
    shown = C.copy()
    np.fill_diagonal(shown, np.nan)             # r = 1 by construction, uninformative

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 72 * MM), width_ratios=[1.45, 1])

    ax = axes[0]
    cmap = mpl.colors.LinearSegmentedColormap.from_list(
        "oi_sequential", cfg["figures"]["sequential_stops"])
    cmap = cmap.with_extremes(bad=cfg["figures"]["masked_cell"])
    im = ax.imshow(shown, cmap=cmap, vmin=vmin, vmax=vmax)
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

    # the question the heatmap is really being asked, answered directly
    ax = axes[1]
    rng = np.random.default_rng(0)
    within = {c: [] for c in conds}
    between = []
    for i in range(n):
        for j in range(i + 1, n):
            (within[cond[i]] if cond[i] == cond[j] else between).append(Cfull[i, j])
    cols = [(0, "between\nconditions", np.array(between), "#9E9E9E")] + \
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
    save(fig, out, "figR3_sample_correlation",
         cfg,
         f"**Between-run correlation on measured values.** Pearson r over the "
         f"{int(fixed.sum())} protein groups measured in all 15 runs, from "
         "`layers['normalized']`. Fixing the protein set means every value is computed from "
         "the same proteins and no imputed value enters. (A) all run pairs; the diagonal is "
         f"masked because r = 1 there by construction, and the scale spans {vmin:.2f}-{vmax:.2f}, "
         "the range the off-diagonal values occupy, so small differences are visually "
         "expanded. (B) the same 105 pairwise values split into the 30 within-condition and "
         "75 between-condition pairs, with medians. Runs 001 and especially 002 correlate "
         f"less well with the rest. Within-condition pairs are not systematically more similar "
         f"than between-condition pairs: median r is "
         + ", ".join(f"{k} {v:.3f}" for k, v in med.items()) +
         ", so within-WT is in fact the lowest of the four, pulled down by run 002. "
         "The equivalent heatmap on the imputed matrix "
         "shows stronger condition blocks, but that comparison changes the protein set and "
         "the imputation at once and so cannot attribute the difference to imputation; it is "
         "kept as a diagnostic in `results/figures/fig05_sample_correlation`.", man)


def figR4_volcano(a, cfg, out, man):
    """Q: how does ProteoFlux significance relate to measurement coverage?"""
    cov_c = cfg["figures"]["coverage_colors"]
    cov_m = cfg["figures"]["coverage_markers"]
    cov_l = cfg["figures"]["coverage_labels"]
    cov_f = cfg["figures"]["coverage_filled"]
    red = cfg["figures"]["annotation_red"]
    thr = float(cfg["qvalue_threshold"])
    ev = pfqc.evidence_tiers(a, cfg)

    xall = ev.log2fc.to_numpy()
    yall = -np.log10(np.clip(ev.qvalue.to_numpy(), 1e-300, None))
    xlim = np.ceil(np.nanmax(np.abs(xall)) * 2) / 2   # symmetric, nothing clipped
    ylim = np.ceil(np.nanmax(yall)) + 0.5

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 68 * MM), sharex=True, sharey=True)
    for ax, cn, letter in zip(axes, cfg["contrasts"], "ABC"):
        s = ev[ev.contrast == cn]
        klass = coverage_class(s.min_observed.to_numpy())
        y = -np.log10(np.clip(s.qvalue.to_numpy(), 1e-300, None))
        for k in COV_ORDER:                           # densest class drawn first
            sel = klass == k
            flag = k == "one_zero"
            ax.plot(s.log2fc.to_numpy()[sel], y[sel], ls="none", marker=cov_m[k],
                    ms=2.6 if flag else 2.1,
                    mfc=cov_c[k] if cov_f[k] else "none", mec=cov_c[k],
                    mew=0 if cov_f[k] else 0.5,
                    alpha=0.9 if flag else 0.7,
                    zorder=3 if flag else 2, rasterized=True)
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
    fig.legend(handles=[Line2D([], [], marker=cov_m[k], ls="", ms=4,
                               mfc=cov_c[k] if cov_f[k] else "none",
                               mec=cov_c[k], mew=0.6, label=cov_l[k])
                        for k in COV_ORDER],
               loc="lower center", ncol=3, fontsize=6.5, bbox_to_anchor=(0.5, -0.02),
               handletextpad=0.4, columnspacing=1.6)
    fig.subplots_adjust(left=0.075, right=0.99, top=0.86, bottom=0.30, wspace=0.10)
    save(fig, out, "figR4_volcano", cfg,
         "**ProteoFlux differential abundance against measurement coverage.** Fold changes "
         "and q-values are ProteoFlux's own `varm['log2fc']` and `varm['q_ebayes']` "
         "(moderated eBayes), plotted exactly as exported; nothing is recomputed. Each of "
         "the 3582 protein groups is shaded by how many of the 5 replicates were measured in "
         "the *weaker* of the two conditions, which is the smaller of the two "
         "condition-specific counts, not the workbook's `Observed_<contrast>` column (that "
         "column is the maximum and would hide the weaker side). Axes are shared across "
         "contrasts and no point is clipped. The dashed line is q = 0.05. Significance and "
         "measurement evidence are encoded separately, by vertical position and by shade "
         "respectively: proteins near the top are the ones with the smallest q-values, and "
         "the pale open markers among them have no measurement at all in one condition.", man)


# --------------------------------------------------------------------------- #
def main(argv: list[str]) -> int:
    cfg = pfqc.load_config(argv[0] if argv else None)
    out = pfqc.ensure_outdir(cfg, "figures_publication")
    style()
    a = pfqc.load_h5ad(cfg)
    man: list[tuple[str, str]] = []
    print("figures ->", out)
    figR1_missingness(a, cfg, out, man)
    figR2_intensities(a, cfg, out, man)
    figR3_correlation(a, cfg, out, man)
    figR4_volcano(a, cfg, out, man)

    f = cfg["figures"]
    L = ["# Publication figures (revised)\n",
         f"{', '.join(f['formats'])}, PNG at {f['png_dpi']} dpi, `pdf.fonttype` 42 so text "
         "stays editable. R1 and R3 are single-column (85-95 mm); R2 and R4 are "
         f"double-column ({f.get('width_mm',180)} mm).\n",
         "These revise four of the historical figures. The originals are unchanged and "
         "still regenerate from `03_figures.py`, `05_figures_diagnostics.py` and "
         "`09_figures_proda.py`.\n",
         "## Colour\n",
         "Hue means **condition** and nothing else: "
         + ", ".join(f"{k} `{v}`" for k, v in f["condition_colors"].items()) + ".\n",
         "Observation coverage is an ordered variable, so it uses a single-hue lightness "
         "ramp with a shape backup rather than competing hues: "
         + ", ".join(f"{f['coverage_labels'][k]} `{f['coverage_colors'][k]}`"
                     for k in COV_ORDER) + ". "
         f"`{f['annotation_red']}` is reserved for the significance threshold and other "
         "annotation, never for data.\n",
         "## Captions\n"]
    for name, cap in man:
        L.append(f"**{name}.** {cap}\n")
    (out / "CAPTIONS.md").write_text("\n".join(L))
    print("wrote", out / "CAPTIONS.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
