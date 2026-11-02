#!/usr/bin/env python3
"""Phase 3 - exploratory figures, drawn to the project figure specification.

Style contract (see README.md):
  left/bottom spines only at 0.75 pt black, no gridlines, no background fill;
  outward ticks (major 2.5/0.75 pt, minor 1.5/0.6 pt); Arial with Helvetica and
  Liberation Sans fallbacks; 7 pt ticks, 8 pt axis labels, 8 pt bold panel
  letters outside the axes; axis labels carry units in square brackets; bar
  y-axes start at zero; 180 mm double-column width; vector output with
  pdf.fonttype 42.

Colour is hierarchy, not variety: black leads, #B3B3B3 is the subordinate
control axis, and #B02418 is reserved for annotation and never for a data
series. Palettes are checked by validate_palette.py --figure-spec.

Every figure states the matrix it was drawn from, in its caption and in
results/figures/FIGURES.md. Imputed cells are never drawn as if observed.
No statistic is recomputed and no protein is silently dropped.
"""
from __future__ import annotations

import sys

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import pfqc

from pfstyle import (MM, PANEL_XY, fw, label_blocks, label_points,
                     minor_x, minor_y, panel, save, style, zero_based)


# --------------------------------------------------------------------------- #
def fig_missingness(a, cfg, outdir, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    grey = cfg["figures"]["secondary_grey"]
    red = cfg["figures"]["annotation_red"]
    m = pfqc.matrices(a)
    raw = m["raw"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    pct = 100 * np.isnan(raw).mean(axis=1)
    medraw = np.array([np.median(np.log2(raw[i][np.isfinite(raw[i]) & (raw[i] > 0)]))
                       for i in range(a.n_obs)])
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 52 * MM), width_ratios=[2.7, 1])

    # A - per sample, with the control variable on a subordinate right axis
    ax = axes[0]
    x = np.arange(len(order))
    ax.bar(x, pct[order], color=[cc[cond[i]] for i in order], width=0.7, linewidth=0)
    ax.set_xticks(x)
    ax.set_xticklabels([names[i] for i in order])
    ax.set_xlabel("MS run [sample]")
    ax.set_ylabel("Missing raw intensities [%]")
    zero_based(ax, 46)
    ax.set_xlim(-0.8, len(order) - 0.2)
    label_blocks(ax, order, cond, cc)
    worst = int(np.argmax(pct))
    ax.annotate("worst run", xy=(order.index(worst) + 0.36, pct[worst]), xytext=(13, 7),
                textcoords="offset points", ha="left", va="center", fontsize=7, color=red,
                arrowprops=dict(arrowstyle="-", lw=0.6, color=red, shrinkA=0, shrinkB=1.5))
    ax2 = ax.twinx()
    ax2.plot(x, medraw[order], ls="none", marker="s", ms=2.6, mfc=grey, mec=grey)
    ax2.set_ylabel("Median raw intensity [log2]", color=grey)
    ax2.tick_params(axis="y", colors=grey, direction="out")
    ax2.spines["right"].set(visible=True, color=grey, linewidth=0.75)
    ax2.spines["top"].set_visible(False)
    ax2.set_ylim(15, 19)
    minor_y(ax2)
    panel(ax, "A", (-0.085, 1.17))

    # B - per condition: mean + SD, replicates overlaid as open circles
    ax = axes[1]
    rng = np.random.default_rng(0)
    for k, c in enumerate(conds):
        v = pct[cond == c]
        ax.bar(k, v.mean(), yerr=v.std(ddof=1), width=0.6, color=cc[c], linewidth=0,
               error_kw=dict(elinewidth=0.75, capsize=1.5, capthick=0.75, ecolor="black"))
        ax.plot(k + rng.uniform(-0.14, 0.14, v.size), v, ls="none", marker="o",
                ms=4, mfc="white", mec="black", mew=0.5)
    ax.set_xticks(range(len(conds)))
    ax.set_xticklabels(conds)
    ax.set_xlabel("Condition")
    ax.set_ylabel("Missing raw intensities [%]")
    zero_based(ax, 46)
    ax.set_xlim(-0.6, len(conds) - 0.4)
    ax.text(0.97, 0.97, "n = 5 runs\nper condition", transform=ax.transAxes,
            ha="right", va="top", fontsize=7)
    panel(ax, "B")

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.92), w_pad=3.2)
    save(fig, outdir, "fig01_missingness", cfg,
         "Missingness per MS run (A) and per condition (B). Matrix: `layers['raw']`; a cell "
         "counts as missing when its raw intensity is NaN, and every such cell was imputed in "
         "`X`. In A the grey right-hand axis carries the control variable, the median observed "
         "raw intensity per run. In B bars are the condition mean with SD, open circles are the "
         "five individual runs. Bar axes start at zero.", man)


def fig_detection(a, cfg, outdir, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    obs = pfqc.observed_counts(a, conds)
    nrep = pfqc.replicates_per_condition(a, conds)
    k = max(nrep.values())

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 52 * MM), width_ratios=[1.35, 1])

    ax = axes[0]
    width = 0.26
    xs = np.arange(k + 1)
    heights = {}
    for i, c in enumerate(conds):
        h = np.array([int((obs[c] == j).sum()) for j in xs])
        heights[c] = h
        ax.bar(xs + (i - 1) * width, h, width=width * 0.9, color=cc[c], linewidth=0)
    for i, c in enumerate(conds):          # direct labels, no legend
        ax.text(xs[-1] + (i - 1) * width, heights[c][-1] + 60, c, ha="center",
                va="bottom", fontsize=7, color=cc[c])
    ax.set_xticks(xs)
    ax.set_xlabel(f"Replicates with an observed value [of {k}]")
    ax.set_ylabel("Protein groups [count]")
    zero_based(ax, 3300)
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    panel(ax, "A", (-0.20, 1.17))

    ax = axes[1]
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
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xscale("log")
    ax.set_xlabel("Protein groups [count, log scale]")
    ax.set_ylabel("Detected in")
    for yi, v in zip(y, vals):
        ax.text(v * 1.18, yi, str(v), va="center", fontsize=6.5)
    ax.set_xlim(1, max(vals) * 4)
    ax.tick_params(axis="y", length=0)
    panel(ax, "B", (-0.30, 1.17))

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.92), w_pad=3.0)
    save(fig, outdir, "fig02_detection_frequency", cfg,
         "Protein detection frequency. Matrix: `layers['raw']`. (A) how many replicates of each "
         "condition carry an observed value, series direct-labelled. (B) which conditions a "
         "protein group is seen in at all; single-condition bars take that condition's colour, "
         "shared ones black. Absence is detection failure or true absence and these data cannot "
         "separate the two.", man)


def fig_intensities(a, cfg, outdir, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfqc.matrices(a)
    imp = pfqc.imputation_mask(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 56 * MM))
    data = {
        0: [np.log2(m["raw"][i][np.isfinite(m["raw"][i]) & (m["raw"][i] > 0)]) for i in order],
        1: [m["normalized"][i][np.isfinite(m["normalized"][i])] for i in order],
    }
    titles = ["Raw", "Normalized, observed cells only", "Analysis matrix X, split by evidence"]
    for k, ax in enumerate(axes):
        if k < 2:
            bp = ax.boxplot(data[k], positions=np.arange(len(order)), widths=0.6,
                            showfliers=False, patch_artist=True, whis=(5, 95))
            for patch, i in zip(bp["boxes"], order):
                patch.set(facecolor=cc[cond[i]], edgecolor="black", linewidth=0.5)
            for key in ("whiskers", "caps"):
                for ln in bp[key]:
                    ln.set(color="black", linewidth=0.6)
            for ln in bp["medians"]:
                ln.set(color="white", linewidth=0.8)
        else:
            for p, i in enumerate(order):
                o, f = m["X"][i][~imp[i]], m["X"][i][imp[i]]
                ax.vlines(p - 0.16, *np.percentile(o, [5, 95]), color=cc[cond[i]], lw=0.75)
                ax.plot(p - 0.16, np.median(o), ls="none", marker="o", ms=3,
                        mfc=cc[cond[i]], mec=cc[cond[i]], mew=0.5)
                if f.size:
                    ax.vlines(p + 0.16, *np.percentile(f, [5, 95]), color=cc[cond[i]],
                              lw=0.75, ls=(0, (2, 1.4)))
                    ax.plot(p + 0.16, np.median(f), ls="none", marker="o", ms=3,
                            mfc="white", mec=cc[cond[i]], mew=0.6)
            ax.text(0.03, 0.02, "filled: observed\nopen: imputed", transform=ax.transAxes,
                    fontsize=6.5, va="bottom", ha="left")
        ax.set_title(titles[k], fontsize=7.5, loc="left", pad=11)
        ax.set_xticks(np.arange(len(order)))
        ax.set_xticklabels([names[i] for i in order], rotation=90)
        ax.set_xlabel("MS run [sample]")
        ax.set_xlim(-0.8, len(order) - 0.2)
        ax.set_ylim(6, 24)
        minor_y(ax)
        label_blocks(ax, order, cond, cc, y=1.015)
        panel(ax, "ABC"[k], (-0.26, 1.24))
    axes[0].set_ylabel("Protein intensity [log2]")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.90), w_pad=2.0)
    save(fig, outdir, "fig03_intensity_distributions", cfg,
         "Intensity distributions. (A) log2 of `layers['raw']`, observed cells only. "
         "(B) `layers['normalized']`, observed cells only - the matrix normalization acts on. "
         "(C) the analysis matrix `X`, with observed and imputed cells drawn separately "
         "(median, 5-95%); imputed cells sit at or below the detection limit by construction, "
         "so pooling them with B would misrepresent the distribution. Boxes in A and B are "
         "median, IQR and 5-95% whiskers.", man)


def fig_pca(a, cfg, outdir, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    pcs = np.asarray(a.obsm["X_pca"], dtype=float)
    vr = np.asarray(a.uns["pca"]["variance_ratio"], dtype=float)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    pct = 100 * np.isnan(pfqc.matrices(a)["raw"]).mean(axis=1)
    mk = {c: s for c, s in zip(conds, ["o", "^", "s"])}

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 56 * MM))
    for ax, (i, j), letter in zip(axes[:2], [(0, 1), (0, 2)], "AB"):
        for c in conds:
            s = cond == c
            ax.plot(pcs[s, i], pcs[s, j], ls="none", marker=mk[c], ms=3.6,
                    mfc=cc[c], mec="white", mew=0.4)
        label_points(ax, pcs[:, i], pcs[:, j], names)
        ax.set_xlabel(f"PC{i+1} [{100*vr[i]:.1f}% of variance]")
        ax.set_ylabel(f"PC{j+1} [{100*vr[j]:.1f}% of variance]")
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.30, 1.14))

    ax = axes[2]
    from scipy.stats import pearsonr
    r, pv = pearsonr(pct, pcs[:, 0])
    for c in conds:
        s = cond == c
        ax.plot(pct[s], pcs[s, 0], ls="none", marker=mk[c], ms=3.6,
                mfc=cc[c], mec="white", mew=0.4)
    fit = np.polyfit(pct, pcs[:, 0], 1)
    xg = np.linspace(pct.min(), pct.max(), 50)
    ax.plot(xg, np.polyval(fit, xg), color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlabel("Missing raw intensities [%]")
    ax.set_ylabel("PC1 [a.u.]")
    ax.text(0.96, 0.96, f"r = {r:+.3f}", transform=ax.transAxes, ha="right", va="top",
            fontsize=7, color=red)
    # direct labels for the condition encoding, led into the empty upper right
    for c, (fx, fy) in zip(conds, [(0.33, 0.93), (0.70, 0.66), (0.52, 0.80)]):
        sel = np.flatnonzero(cond == c)
        k = sel[int(np.argmax(pcs[sel, 0]))]
        ax.annotate(c, xy=(pct[k], pcs[k, 0]), xycoords="data",
                    xytext=(fx, fy), textcoords="axes fraction",
                    fontsize=7.5, color=cc[c], ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=cc[c],
                                    shrinkA=1, shrinkB=2.5))
    minor_x(ax); minor_y(ax)
    panel(ax, "C", (-0.30, 1.14))

    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.93), w_pad=2.4)
    save(fig, outdir, "fig04_pca", cfg,
         "PCA. Coordinates are ProteoFlux's own `obsm['X_pca']`, which reproduces exactly from "
         "`layers['centered']` - the separate QC matrix whose missing cells carry a filled "
         "value - and **not** from the imputed analysis matrix `X`. Overall "
         f"{100*np.isnan(pfqc.matrices(a)['raw']).mean():.1f}% of cells are missing and filled, so sample spread "
         "partly reflects detection depth. (C) makes that explicit: PC1 against per-run raw "
         "missingness, with a least-squares guide line in red (annotation, not a data series). "
         "Pearson r; n = 15 runs. Condition is encoded by colour and marker shape and is "
         "direct-labelled. The phase-2 report compares this embedding with the analysis "
         "matrix, which separates the conditions far more strongly.", man)


def fig_corr(a, cfg, outdir, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    m = pfqc.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    norm, n = m["normalized"], a.n_obs
    C = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            b = np.isfinite(norm[i]) & np.isfinite(norm[j])
            if b.sum() > 2:
                C[i, j] = np.corrcoef(norm[i, b], norm[j, b])[0, 1]
    mats = [C[np.ix_(order, order)], np.corrcoef(m["X"])[np.ix_(order, order)]]
    lo = min(np.nanmin(M[np.triu_indices(n, 1)]) for M in mats)
    vmin = np.floor(lo * 20) / 20

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 76 * MM))
    titles = ["normalized, observed pairs only", "X (imputed)"]
    for ax, M, t, letter in zip(axes, mats, titles, "AB"):
        im = ax.imshow(M, cmap="cividis", vmin=vmin, vmax=1.0)   # monotonic luminance
        ax.set_xticks(range(n)); ax.set_yticks(range(n))
        ax.set_xticklabels([names[i] for i in order], rotation=90)
        ax.set_yticklabels([names[i] for i in order])
        for lab, i in zip(ax.get_yticklabels(), order):
            lab.set_color(cc[cond[i]])
        for lab, i in zip(ax.get_xticklabels(), order):
            lab.set_color(cc[cond[i]])
        for k in range(1, n):
            if cond[order[k]] != cond[order[k - 1]]:
                ax.axhline(k - 0.5, color="white", lw=0.9)
                ax.axvline(k - 0.5, color="white", lw=0.9)
        ax.set_xlim(-0.5, n - 0.5); ax.set_ylim(n - 0.5, -0.5)
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(t, fontsize=7.5, loc="left", pad=4)
        ax.set_xlabel("MS run [sample]")
        panel(ax, letter, (-0.22, 1.16))
    axes[0].set_ylabel("MS run [sample]", labelpad=34)
    # direct condition labels down the left edge
    start = 0
    for k in range(1, n + 1):
        if k == n or cond[order[k]] != cond[order[start]]:
            c = cond[order[start]]
            axes[0].text(-3.6, (start + k - 1) / 2, c, ha="right", va="center",
                         fontsize=7.5, color=cc[c])
            start = k
    fig.subplots_adjust(left=0.125, right=0.88, top=0.88, bottom=0.17, wspace=0.28)
    cb = fig.colorbar(im, ax=axes, fraction=0.030, pad=0.025)
    cb.set_label("Pearson r [-]", fontsize=8)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7, length=2.5, width=0.75, direction="out")
    save(fig, outdir, "fig05_sample_correlation", cfg,
         "Sample correlation, cividis (monotonic luminance). (A) Pearson r on "
         "`layers['normalized']` using only proteins observed in both runs of a pair, so the "
         "pair-complete subset differs per pair and depends on missingness. (B) the same on the "
         "imputed matrix `X`, where shared imputed values inflate agreement and produce the "
         "condition blocks that A does not show. Runs are ordered by condition; tick labels and "
         f"the left-hand labels carry the condition colour. Scale starts at {vmin:.2f}.", man)


def fig_volcano(a, cfg, outdir, man, ev):
    ec, em = cfg["figures"]["evidence_colors"], cfg["figures"]["evidence_markers"]
    red = cfg["figures"]["annotation_red"]
    thr = float(cfg["qvalue_threshold"])
    tiers = ["not_significant", "full", "weak", "imputation_only"]
    short = {"not_significant": f"q $\\geq$ {thr}", "full": "both sides observed",
             "weak": "weaker side 1-2 of 5", "imputation_only": "one side 0 of 5"}

    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 62 * MM), sharey=True)
    for ax, name, letter in zip(axes, cfg["contrasts"], "ABC"):
        sub = ev[ev.contrast == name]
        y = -np.log10(np.clip(sub.qvalue.to_numpy(), 1e-300, None))
        for t in tiers:
            s = (sub.evidence_tier == t).to_numpy()
            if not s.any():
                continue
            ax.plot(sub.log2fc.to_numpy()[s], y[s], ls="none", marker=em[t],
                    ms=1.9 if t == "not_significant" else 2.5,
                    mfc=ec[t], mec=ec[t], mew=0, alpha=0.85,
                    zorder=2 if t == "not_significant" else 3)
        ax.axhline(-np.log10(thr), color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
        A_, B_ = name.split("_vs_")
        ax.set_xlabel(f"Fold change {A_} $-$ {B_} [log2]")
        ax.set_title(name.replace("_vs_", " vs "), fontsize=7.5, loc="left", pad=10)
        ax.text(0.98, 0.02,
                f"n = {len(sub)} protein groups\n{int(sub.significant.sum())} with q < {thr}",
                transform=ax.transAxes, ha="right", va="bottom", fontsize=6.3,
                bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.0))
        ax.set_ylim(-0.6, 1.16 * float(np.nanmax(y)))
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.17 if letter != "A" else -0.26, 1.17))
    axes[0].set_ylabel("ProteoFlux q-value [$-$log10]")
    # direct labels with leader lines on panel A; colour is locked across panels
    ax, sub = axes[0], ev[ev.contrast == cfg["contrasts"][0]]
    yv = -np.log10(np.clip(sub.qvalue.to_numpy(), 1e-300, None))
    xv = sub.log2fc.to_numpy()
    tv = sub.evidence_tier.to_numpy()
    for t, (fx, fy), ha in [("imputation_only", (0.02, 0.97), "left"),
                            ("weak", (0.60, 0.93), "left"),
                            ("full", (0.70, 0.55), "left"),
                            ("not_significant", (0.05, 0.20), "left")]:
        s_ = tv == t
        k = int(np.argmax(np.where(s_, yv, -np.inf)))      # most significant of the class
        col = ec[t] if t != "not_significant" else "#9A9A9A"
        ax.annotate(short[t], xy=(xv[k], yv[k]), xycoords="data",
                    xytext=(fx, fy), textcoords="axes fraction",
                    fontsize=6.3, color=col, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=col,
                                    shrinkA=1, shrinkB=2))
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.93), w_pad=1.6)
    save(fig, outdir, "fig06_volcano", cfg,
         "Volcano plots. Fold changes and q-values are ProteoFlux's own `varm['log2fc']` and "
         "`varm['q_ebayes']` (moderated eBayes), taken as exported and not recomputed. Colour "
         "and marker shape flag the quantitative evidence behind each point, using the "
         "**smaller** of the two per-condition observed counts; the workbook's "
         "`Observed_<contrast>` is the maximum and would hide the weaker side. Classes are "
         "direct-labelled on A and the colour meaning is locked across all three panels. The "
         "red dashed line is the q threshold (annotation). Points with one side 0 of 5 have no "
         "measurement at all in a condition, so their position is set by the imputation model "
         "rather than by data.", man)


def fig_fc_scatter(a, cfg, outdir, man, ev):
    ec, em = cfg["figures"]["evidence_colors"], cfg["figures"]["evidence_markers"]
    red = cfg["figures"]["annotation_red"]
    x = ev[ev.contrast == "A_vs_WT"].set_index("feature")
    y = ev[ev.contrast == "B_vs_WT"].set_index("feature").loc[x.index]
    tier = np.where((x.min_observed.to_numpy() == 0) | (y.min_observed.to_numpy() == 0),
                    "imputation_only",
                    np.where((x.min_observed.to_numpy() <= 2) | (y.min_observed.to_numpy() <= 2),
                             "weak", "full"))
    short = {"full": "both sides observed", "weak": "a weaker side 1-2 of 5",
             "imputation_only": "a side 0 of 5"}

    fig, axes = plt.subplots(1, 2, figsize=(fw(cfg), 90 * MM))
    for ax, keep, letter in [(axes[0], np.ones(len(x), bool), "A"),
                             (axes[1], tier == "full", "B")]:
        for t in ["full", "weak", "imputation_only"]:
            s = keep & (tier == t)
            if not s.any():
                continue
            ax.plot(x.log2fc.to_numpy()[s], y.log2fc.to_numpy()[s], ls="none",
                    marker=em[t], ms=2.3, mfc=ec[t], mec=ec[t], mew=0, alpha=0.85, zorder=3)
        lim = np.nanmax(np.abs(np.r_[x.log2fc.to_numpy()[keep], y.log2fc.to_numpy()[keep]])) * 1.05
        ax.plot([-lim, lim], [-lim, lim], color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_aspect("equal")
        ax.set_xlabel("Fold change A $-$ WT [log2]")
        ax.set_ylabel("Fold change B $-$ WT [log2]")
        xx, yy = x.log2fc.to_numpy()[keep], y.log2fc.to_numpy()[keep]
        g = np.isfinite(xx) & np.isfinite(yy)
        ax.text(0.03, 0.97, f"n = {int(g.sum())}\nr = {np.corrcoef(xx[g], yy[g])[0,1]:+.2f}",
                transform=ax.transAxes, va="top", fontsize=6.5)
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.26, 1.12))
    axes[0].set_title("All protein groups", fontsize=7.5, loc="left", pad=10)
    axes[1].set_title("Both sides observed in both contrasts", fontsize=7.5, loc="left", pad=10)
    for t, (fx, fy) in zip(["imputation_only", "weak", "full"],
                           [(0.03, 0.82), (0.60, 0.30), (0.60, 0.21)]):
        axes[0].text(fx, fy, short[t], transform=axes[0].transAxes, fontsize=6.3,
                     color=ec[t], ha="left", va="center")
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.94), w_pad=2.6)
    save(fig, outdir, "fig07_fc_concordance", cfg,
         "Fold-change concordance between A vs WT and B vs WT, from ProteoFlux "
         "`varm['log2fc']`. (A) every protein group; the arms along each axis are the "
         "signature of one-sided imputation. (B) only those whose weaker side exceeds 2 of 5 "
         "observed replicates in **both** contrasts, the subset where the correlation is "
         "carried by measurements rather than by a shared imputation floor. The red dashed "
         "line is y = x (annotation). Pearson r. No protein is removed from any table; B is a "
         "display subset and is labelled as such.", man)


# --------------------------------------------------------------------------- #
def main(argv: list[str]) -> int:
    cfg = pfqc.load_config(argv[0] if argv else None)
    outdir = pfqc.ensure_outdir(cfg, "figures")
    style()
    a = pfqc.load_h5ad(cfg)
    ev = pfqc.evidence_tiers(a, cfg)
    man: list[tuple[str, str]] = []
    print("figures ->", outdir)
    fig_missingness(a, cfg, outdir, man)
    fig_detection(a, cfg, outdir, man)
    fig_intensities(a, cfg, outdir, man)
    fig_pca(a, cfg, outdir, man)
    fig_corr(a, cfg, outdir, man)
    fig_volcano(a, cfg, outdir, man, ev)
    fig_fc_scatter(a, cfg, outdir, man, ev)

    f = cfg["figures"]
    L = ["# Figure manifest\n",
         f"Drawn to the project figure specification: {f.get('width_mm',180)} mm width, "
         "left/bottom spines only at 0.75 pt, no gridlines, outward ticks, Arial with "
         "Helvetica/Liberation Sans fallbacks, 8 pt bold panel letters outside the axes, "
         "units in square brackets, bar axes from zero. Output "
         f"{', '.join(f['formats'])} (PNG at {f['png_dpi']} dpi), `pdf.fonttype` 42 so text "
         "stays editable.\n",
         f"Significance throughout = ProteoFlux `q_ebayes` < {cfg['qvalue_threshold']}, as "
         "exported. Nothing is recomputed.\n",
         "## Colour\n",
         "Two locked scales, each fixed across every panel it appears in, drawn from the "
         "restrained Okabe-Ito subset in the order black, blue, amber:\n",
         "| Scale | Value | Colour |", "|---|---|---|"]
    for k, v in f["condition_colors"].items():
        L.append(f"| condition | {k}{' (reference)' if k == 'WT' else ''} | `{v}` |")
    for k, v in f["evidence_colors"].items():
        L.append(f"| evidence tier | {k}{' (reference)' if k == 'full' else ''} | `{v}` |")
    L += ["",
          f"`{f['secondary_grey']}` is used only for the subordinate right-hand control axis "
          f"in fig01A. `{f['annotation_red']}` is reserved for annotation - threshold lines, "
          "guide lines and callouts - and is never a data series.\n",
          "Checked with `python validate_palette.py \"#000000,#0072B2,#E69F00\" --figure-spec`: "
          "worst greyscale relative-luminance gap 0.152 (needs > 0.08) and worst deuteranopia "
          "dE 37.3; adding the non-significant grey `#D9D9D9` keeps both at 0.152 and 19.8. "
          "Marker shape carries the same distinction as colour in figs 4, 6 and 7, so no class "
          "depends on hue alone.\n",
          "## Figures\n", "| Figure | Matrix / source and caveats |", "|---|---|"]
    for name, cap in man:
        L.append(f"| `{name}` | {cap} |")
    L += ["", "## Evidence tiers used in figures 6 and 7\n",
          "`min_observed` is the smaller of the two per-condition counts of non-missing **raw** "
          "intensities in a contrast.\n",
          "| Tier | Rule | Meaning |", "|---|---|---|",
          f"| `full` | min_observed > {cfg['evidence']['weak_max']} | both sides measured in most replicates |",
          f"| `weak` | 1 - {cfg['evidence']['weak_max']} | the weaker side is mostly imputed |",
          f"| `imputation_only` | {cfg['evidence']['imputation_only_max']} | one side has no measurement at all |",
          "", "Tiers annotate; they never change a statistic and never drop a protein from a table."]
    (outdir / "FIGURES.md").write_text("\n".join(L))
    print("wrote", outdir / "FIGURES.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
