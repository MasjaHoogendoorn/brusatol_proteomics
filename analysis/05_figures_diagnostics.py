#!/usr/bin/env python3
"""Phase 2 diagnostic figures - what drives the WT / A / B separation.

Numbering continues from the phase-1 set (fig01-07). Every panel carries a
provenance strip naming the input matrix, the protein filter, the number of
proteins, the missing-value treatment and the samples included; the same detail
is repeated in FIGURES.md. Style and palette come from pfstyle.py and config.yaml.
"""
from __future__ import annotations

import sys
import warnings

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

import pfqc
from pfstyle import MM, fw, label_blocks, minor_x, minor_y, panel, save, style, zero_based

PROV_SIZE = 5.4


def prov(ax, text, y=-0.40):
    """Provenance strip under a panel: matrix, filter, n, NA treatment, samples.

    Kept to short wrapped lines; a 45 mm panel cannot carry a long one.
    """
    ax.text(0.0, y, text, transform=ax.transAxes, fontsize=PROV_SIZE,
            color="#5A5A5A", va="top", ha="left", linespacing=1.35)


def fig_pca_panels(a, cfg, out, man, pcs):
    cc = cfg["figures"]["condition_colors"]
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    mk = {c: s for c, s in zip(conds, ["o", "^", "s"])}
    keys = [
        ("centered", "ProteoFlux QC matrix", None),
        ("X", "Analysis matrix X (imputed)", None),
        ("cc", "Complete case, no imputation", None),
        ("cc_no8", "Complete case, 008 held out", "no8"),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(fw(cfg), 72 * MM))
    for ax, (key, title, sub), letter in zip(axes, keys, "ABCD"):
        Y, meta = pcs[key]
        keep = np.ones(a.n_obs, bool) if sub is None else (names != "008")
        g, nm = cond[keep], names[keep]
        for c in conds:
            s = g == c
            ax.plot(Y[s, 0], Y[s, 1], ls="none", marker=mk[c], ms=3.6,
                    mfc=cc[c], mec="white", mew=0.4)
        for k in range(len(nm)):
            ax.annotate(nm[k], (Y[k, 0], Y[k, 1]), xytext=(2.4, 1.8),
                        textcoords="offset points", fontsize=5.0)
        ax.set_xlabel(f"PC1 [{meta['pc1_var_pct']:.1f}% of variance]")
        if letter == "A":
            ax.set_ylabel(f"PC2 [% of variance]")
        ax.set_title(f"{title}\nsilhouette {meta['silhouette_condition']:.2f} | F "
                     f"{meta['permanova_F']:.3g} | p {meta['permanova_p']:.3g}",
                     fontsize=6.2, loc="left", pad=6)
        prov(ax, meta["prov_short"], y=-0.30)
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.32, 1.30))
    # direct labels, once
    for c, (fx, fy) in zip(conds, [(0.60, 0.10), (0.60, 0.03), (0.86, 0.03)]):
        axes[0].text(fx, fy, c, transform=axes[0].transAxes, fontsize=7,
                     color=cc[c], ha="left", va="bottom")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.79, bottom=0.34, wspace=0.40)
    save(fig, out, "fig08_pca_comparison", cfg,
         "PCA under four representations of the same 15 runs. Condition separation is "
         "quantified by silhouette on PC1-2 and by PERMANOVA pseudo-F with 9999 "
         "permutations. Conditions cluster only in the imputed analysis matrix (B); on "
         "measured values (C) they barely separate, and with run 008 held out (D) the "
         "effect is no longer significant. Run 008 is held out for display only and is "
         "removed from no input or table.", man)


def fig_pca_missingness(a, cfg, out, man, pcs):
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    pct = 100 * np.isnan(pfqc.matrices(a)["raw"]).mean(axis=1)
    mk = {c: s for c, s in zip(conds, ["o", "^", "s"])}
    red = cfg["figures"]["annotation_red"]
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 72 * MM))
    for ax, key, title, letter in [(axes[0], "centered", "ProteoFlux QC matrix", "A"),
                                   (axes[1], "X", "Analysis matrix X (imputed)", "B"),
                                   (axes[2], "cc", "Complete case, no imputation", "C")]:
        Y, meta = pcs[key]
        sc = ax.scatter(Y[:, 0], Y[:, 1], c=pct, cmap="cividis", s=28,
                        edgecolor="white", linewidth=0.4, zorder=3,
                        vmin=pct.min(), vmax=pct.max())
        for k in range(a.n_obs):
            ax.annotate(names[k], (Y[k, 0], Y[k, 1]), xytext=(2.4, 1.8),
                        textcoords="offset points", fontsize=5.0)
        ax.set_xlabel(f"PC1 [{meta['pc1_var_pct']:.1f}% of variance]")
        ax.set_title(f"{title}\nPC1 vs missingness  r = {meta['r_pc1_missingness']:+.3f}",
                     fontsize=6.4, loc="left", pad=6, color="black")
        prov(ax, meta["prov_short"], y=-0.26)
        minor_x(ax); minor_y(ax)
        panel(ax, letter, (-0.26, 1.26))
    axes[0].set_ylabel("PC2 [% of variance]")
    fig.subplots_adjust(left=0.075, right=0.88, top=0.80, bottom=0.30, wspace=0.30)
    cb = fig.colorbar(sc, ax=axes, fraction=0.022, pad=0.015)
    cb.set_label("Missing raw intensities [%]", fontsize=7.5)
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=6.5, length=2.5, width=0.75, direction="out")
    save(fig, out, "fig09_pca_by_missingness", cfg,
         "The same three embeddings coloured by per-run missingness rather than by "
         "condition, with marker colour on a monotonic-luminance scale. PC1 orders the "
         "runs by how much of each was measured in every representation, including the "
         "one built only from proteins with no missing values at all.", man)


def fig_coverage(a, cfg, out, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    grey = cfg["figures"]["secondary_grey"]
    m = pfqc.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    quant = np.isfinite(m["raw"]).sum(axis=1)
    totsc = np.nansum(m["spectral_counts"], axis=1)
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 70 * MM), width_ratios=[1.5, 1, 1])

    ax = axes[0]
    x = np.arange(len(order))
    ax.bar(x, quant[order], color=[cc[cond[i]] for i in order], width=0.7, linewidth=0)
    ax.set_xticks(x); ax.set_xticklabels([names[i] for i in order], rotation=90)
    ax.set_xlabel("MS run [sample]"); ax.set_ylabel("Proteins quantified [count]")
    zero_based(ax, 3800); ax.set_xlim(-0.8, len(order) - 0.2)
    label_blocks(ax, order, cond, cc)
    ax2 = ax.twinx()
    ax2.plot(x, totsc[order] / 1e3, ls="none", marker="s", ms=2.6, mfc=grey, mec=grey)
    ax2.set_ylabel("Total spectral counts [thousands]", color=grey)
    ax2.tick_params(axis="y", colors=grey, direction="out")
    ax2.spines["right"].set(visible=True, color=grey, linewidth=0.75)
    ax2.spines["top"].set_visible(False); ax2.set_ylim(0, 70); minor_y(ax2)
    prov(ax, "layers['raw'] | n=3582, no filter\nno imputation | 15 runs", y=-0.62)
    panel(ax, "A", (-0.16, 1.17))

    ax = axes[1]
    obs = pfqc.observed_counts(a, conds)
    cum = {c: [100 * (obs[c] >= k).mean() for k in range(1, 6)] for c in conds}
    dy = {"WT": -3.2, "A": 0.0, "B": +3.2}          # stagger near-identical endpoints
    for c in conds:
        ax.plot(range(1, 6), cum[c], marker="o", ms=3, color=cc[c], lw=0.9)
        ax.text(5.10, cum[c][-1] + dy[c], c, fontsize=7, color=cc[c], va="center")
    ax.set_xticks(range(1, 6)); ax.set_xlim(0.8, 5.6)
    ax.set_xlabel("Observed in at least k replicates [k]")
    ax.set_ylabel("Protein groups [%]"); zero_based(ax, 100)
    prov(ax, "layers['raw'] | n=3582, no filter\nno imputation | 15 runs", y=-0.42)
    panel(ax, "B", (-0.34, 1.17))

    ax = axes[2]
    det = pfqc.detection_by_abundance(a, conds, reference="WT")
    for c in conds:
        ax.plot(det.ref_mid, det[f"detected_pct_{c}"], marker="o", ms=3, color=cc[c], lw=0.9)
        ax.text(det.ref_mid.iloc[0] - 0.4, det[f"detected_pct_{c}"].iloc[0], c,
                fontsize=7, color=cc[c], va="center", ha="right")
    ax.set_xlabel("WT abundance decile midpoint [log2]")
    ax.set_ylabel("Detected [%]"); zero_based(ax, 105)
    ax.set_xlim(det.ref_mid.min() - 2.2, det.ref_mid.max() + 0.6)
    minor_x(ax)
    prov(ax, "normalized | binned by WT mean\nn=3575 with a WT value | 15 runs", y=-0.42)
    panel(ax, "C", (-0.34, 1.17))
    fig.subplots_adjust(left=0.065, right=0.955, top=0.86, bottom=0.40, wspace=0.52)
    save(fig, out, "fig10_coverage", cfg,
         "Detection coverage. (A) proteins quantified per run, with total spectral counts "
         "on the subordinate grey axis. (B) the share of the proteome reaching at least k "
         "observations in each condition. (C) detection rate against abundance estimated "
         "from WT alone, so a protein's bin does not depend on detection in the condition "
         "being scored: B tracks WT at every level while A falls far below both until the "
         "most abundant decile. A genuine global abundance reduction in A would look the "
         "same, because median normalisation removes any global scale change.", man)


def fig_intensity_conditions(a, cfg, out, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    m = pfqc.matrices(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    ccm = pfqc.complete_case_mask(a)
    norm, raw = m["normalized"], m["raw"]
    renorm = pfqc.renormalise_on_common_set(a, ccm)
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 58 * MM))

    ax = axes[0]
    data = [norm[i][ccm] for i in order]
    bp = ax.boxplot(data, positions=np.arange(len(order)), widths=0.6, showfliers=False,
                    patch_artist=True, whis=(5, 95))
    for p_, i in zip(bp["boxes"], order):
        p_.set(facecolor=cc[cond[i]], edgecolor="black", linewidth=0.5)
    for k in ("whiskers", "caps"):
        for ln in bp[k]:
            ln.set(color="black", linewidth=0.6)
    for ln in bp["medians"]:
        ln.set(color="white", linewidth=0.8)
    ax.set_xticks(np.arange(len(order))); ax.set_xticklabels([names[i] for i in order], rotation=90)
    ax.set_xlabel("MS run [sample]"); ax.set_ylabel("Protein intensity [log2]")
    ax.set_xlim(-0.8, len(order) - 0.2); minor_y(ax)
    label_blocks(ax, order, cond, cc, y=1.015)
    prov(ax, "normalized | complete case\nn=2117 | no imputation | 15 runs", y=-0.72)
    panel(ax, "A", (-0.28, 1.22))

    ax = axes[1]
    gaps = np.nanmedian(np.log2(raw), axis=1) - np.nanmedian(np.log2(raw)[:, ccm], axis=1)
    for k, i in enumerate(order):
        ax.plot(k, gaps[i], ls="none", marker="o", ms=4, mfc=cc[cond[i]], mec="white", mew=0.4)
    ax.axhline(np.median(gaps), color=red, lw=0.6, ls=(0, (3, 2)))
    ax.set_xticks(np.arange(len(order))); ax.set_xticklabels([names[i] for i in order], rotation=90)
    ax.set_xlabel("MS run [sample]")
    ax.set_ylabel("Reference gap [log2]")
    ax.set_xlim(-0.8, len(order) - 0.2); minor_y(ax)
    label_blocks(ax, order, cond, cc, y=1.015)
    i8 = names.index("008")
    ax.annotate("008", xy=(order.index(i8), gaps[i8]), xytext=(9, -1),
                textcoords="offset points", fontsize=6, color=red, va="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color=red, shrinkA=0, shrinkB=2))
    prov(ax, "log2 raw | own observed set vs\nthe shared 2117 | 15 runs", y=-0.72)
    panel(ax, "B", (-0.28, 1.22))

    ax = axes[2]
    xs = np.arange(3)
    lab = ["A - WT", "B - WT", "A - B"]
    pairs = [("A", "WT"), ("B", "WT"), ("A", "B")]
    pf = [np.median(norm[cond == p][:, ccm].mean(0) - norm[cond == q][:, ccm].mean(0)) for p, q in pairs]
    rn = [np.median(renorm[cond == p][:, ccm].mean(0) - renorm[cond == q][:, ccm].mean(0)) for p, q in pairs]
    ax.bar(xs - 0.18, pf, width=0.32, color="black", linewidth=0)
    ax.bar(xs + 0.18, rn, width=0.32, color=cfg["figures"]["secondary_grey"], linewidth=0)
    ax.axhline(0, color="black", lw=0.75)
    ax.set_xticks(xs); ax.set_xticklabels(lab)
    ax.set_xlabel("Contrast"); ax.set_ylabel("Median fold change [log2]")
    ax.text(xs[0] - 0.33, pf[0] - 0.07, "as normalised\nby ProteoFlux", ha="left", va="top",
            fontsize=6, color="black")
    ax.text(xs[0] + 0.20, rn[0] + 0.04, "re-normalised on\nthe shared 2117", ha="left",
            va="bottom", fontsize=6, color="#6E6E6E")
    ax.set_ylim(-0.80, 0.46); minor_y(ax)
    prov(ax, "complete case | n=2117\nno imputation | 15 runs", y=-0.72)
    panel(ax, "C", (-0.46, 1.22))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.86, bottom=0.42, wspace=0.54)
    save(fig, out, "fig11_intensity_and_normalisation", cfg,
         "Observed intensities and the normalisation reference. (A) complete-case "
         "distributions per run. (B) the gap between each run's own observed median and "
         "its median over the shared 2117 proteins: ProteoFlux equalises the former, so "
         "runs whose low-abundance tail is missing (008 above all) are pushed down. "
         "(C) the consequence - condition A's apparent downshift on fully measured "
         "proteins largely disappears when every run is instead equalised over the same "
         "protein set. The re-normalisation is a diagnostic, not a correction: it assumes "
         "the shared set is not itself shifted by treatment.", man)


def fig_missingness_vs_significance(a, cfg, out, man):
    ec, em = cfg["figures"]["evidence_colors"], cfg["figures"]["evidence_markers"]
    red = cfg["figures"]["annotation_red"]
    conds = cfg["conditions"]
    ev = pfqc.evidence_tiers(a, cfg)
    norm = pfqc.matrices(a)["normalized"]
    imp_frac = pd.Series(np.isnan(norm).mean(axis=0), index=a.var_names.astype(str))
    thr = float(cfg["qvalue_threshold"])
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 66 * MM), sharey=False)

    ax = axes[0]
    for name, c, mkr in zip(cfg["contrasts"], ["#000000", "#0072B2", "#E69F00"], ["o", "^", "s"]):
        sub = ev[ev.contrast == name]
        xs, ys = [], []
        for k in sorted(sub.min_observed.unique()):
            s = sub[sub.min_observed == k]
            xs.append(k); ys.append(100 * s.significant.mean())
        ax.plot(xs, ys, marker=mkr, ms=3, color=c, lw=0.9)
        ax.text(xs[-1] + 0.12, ys[-1], name.replace("_vs_", " vs "), fontsize=6, color=c, va="center")
    ax.set_xlabel("Observed replicates on the weaker side [of 5]")
    ax.set_ylabel(f"Called significant [%]")
    zero_based(ax, 105); ax.set_xlim(-0.4, 6.6); ax.set_xticks(range(6))
    prov(ax, f"q_ebayes < {thr} as exported\nn=3582 | nothing recomputed", y=-0.34)
    panel(ax, "A", (-0.26, 1.17))

    ax = axes[1]
    for name, c, mkr in zip(cfg["contrasts"], ["#000000", "#0072B2", "#E69F00"], ["o", "^", "s"]):
        sub = ev[ev.contrast == name].set_index("feature")
        f = imp_frac.loc[sub.index].to_numpy()
        bins = np.array([0, .001, .2, .4, .6, .8, 1.01])
        xs, ys = [], []
        for i in range(len(bins) - 1):
            s = (f >= bins[i]) & (f < bins[i + 1])
            if s.sum() < 10:
                continue
            xs.append(100 * (bins[i] + bins[i + 1]) / 2)
            ys.append(100 * sub.significant.to_numpy()[s].mean())
        ax.plot(xs, ys, marker=mkr, ms=3, color=c, lw=0.9)
    ax.set_xlabel("Imputed cells for that protein [%]")
    ax.set_ylabel("Called significant [%]")
    zero_based(ax, 105); minor_x(ax)
    prov(ax, "imputed = normalized NaN vs X\nn=3582 | nothing recomputed", y=-0.34)
    panel(ax, "B", (-0.30, 1.17))

    ax = axes[2]
    rv = pd.Series(np.asarray(a.uns["residual_variance"], float), index=a.var_names.astype(str))
    sub = ev[ev.contrast == "A_vs_WT"].set_index("feature")
    for tier in ["full", "weak", "imputation_only"]:
        lo = sub.min_observed.to_numpy()
        memb = {"full": lo > 2, "weak": (lo >= 1) & (lo <= 2), "imputation_only": lo == 0}[tier]
        v = rv.loc[sub.index].to_numpy()[memb]
        v = v[np.isfinite(v)]
        ax.plot(np.full(v.size, ["full", "weak", "imputation_only"].index(tier))
                + np.random.default_rng(0).uniform(-0.17, 0.17, v.size), v,
                ls="none", marker=em[tier], ms=1.4, mfc=ec[tier], mec=ec[tier], alpha=0.35)
        ax.plot([["full", "weak", "imputation_only"].index(tier) - 0.3,
                 ["full", "weak", "imputation_only"].index(tier) + 0.3],
                [np.median(v)] * 2, color=red, lw=1.0, zorder=5)
    ax.set_xticks(range(3))
    ax.set_xticklabels(["both sides\nobserved", "weaker side\n1-2 of 5", "one side\n0 of 5"])
    ax.set_xlabel("Quantitative evidence")
    ax.set_ylabel("limma residual variance [log2$^2$]")
    zero_based(ax, 1.2); ax.set_xlim(-0.6, 2.6)
    prov(ax, "uns['residual_variance'] | n=3582 | red bar = median\n"
             "y-axis truncated at 1.2; maximum is 4.32", y=-0.34)
    panel(ax, "C", (-0.30, 1.17))
    fig.subplots_adjust(left=0.075, right=0.975, top=0.90, bottom=0.34, wspace=0.42)
    save(fig, out, "fig12_missingness_vs_significance", cfg,
         "Missingness against differential significance, using the ProteoFlux q-values "
         "exactly as exported. (A) the share of proteins called significant rises steeply "
         "as the weaker side of a contrast loses observations. (B) the same against the "
         "fraction of a protein's cells that were imputed. (C) limma's residual variance "
         "collapses for proteins with an unobserved side, which is the mechanism: a "
         "near-zero within-condition spread makes the t denominator small. No statistic "
         "was recomputed.", man)


def fig_examples(a, cfg, out, man):
    conds, cc = cfg["conditions"], cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    m = pfqc.matrices(a)
    norm, X = m["normalized"], m["X"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    ev = pfqc.evidence_tiers(a, cfg)
    sub = ev[ev.contrast == "A_vs_WT"].set_index("feature")
    ids = a.var_names.astype(str)
    up = a.var["PRECURSORS_USED"].to_numpy()

    def pick(mask, by, largest=True):
        c = np.flatnonzero(mask)
        if c.size == 0:
            return None
        return c[np.argsort(by[c])[-1 if largest else 0]]

    lo = sub.min_observed.to_numpy()
    q = sub.qvalue.to_numpy()
    fc = sub.log2fc.to_numpy()
    sig = sub.significant.to_numpy()
    chosen = [
        ("Well measured, significant", pick((lo == 5) & sig & (up >= 10), np.abs(fc))),
        ("Well measured, not significant", pick((lo == 5) & ~sig & (up >= 10), -np.abs(fc))),
        ("Weaker side 1 of 5", pick((lo == 1) & sig, -q, largest=False)),
        ("A never detected (0 of 5)", pick((lo == 0) & sig, -q, largest=False)),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(fw(cfg), 74 * MM))
    floor = np.nanmin(norm) - 1.4
    for ax, (title, idx), letter in zip(axes, chosen, "ABCD"):
        for k, i in enumerate(order):
            v = norm[i, idx]
            if np.isfinite(v):
                ax.plot(k, v, ls="none", marker="o", ms=4, mfc=cc[cond[i]], mec="white", mew=0.4)
            else:
                ax.plot(k, floor, ls="none", marker="o", ms=4, mfc="white",
                        mec=cc[cond[i]], mew=0.7)
                ax.plot(k, X[i, idx], ls="none", marker="x", ms=3.4,
                        mec=red, mew=0.7)
        ax.axhline(floor + 0.7, color="#CCCCCC", lw=0.6, ls=(0, (2, 2)))
        ax.text(len(order) - 0.3, floor + 1.15, "not detected", fontsize=5.4,
                color="#6E6E6E", ha="right", va="bottom")
        ax.set_xticks(np.arange(len(order)))
        ax.set_xticklabels([names[i] for i in order], rotation=90)
        ax.set_xlim(-0.8, len(order) - 0.2)
        ax.set_ylim(floor - 0.9, np.nanmax(norm[:, idx]) + 1.6)
        ax.set_xlabel("MS run [sample]")
        gene = str(a.var["GENE_NAMES"].iloc[idx]).split(";")[0][:18]
        ax.set_title(f"{title}\n{gene}", fontsize=6.4, loc="left", pad=10)
        ax.text(0.97, 0.985,
                f"log2FC {fc[idx]:+.2f}\nq = {q[idx]:.1e}\n{int(up[idx])} precursors",
                transform=ax.transAxes, va="top", ha="right", fontsize=5.8,
                bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
        label_blocks(ax, order, cond, cc, y=1.015)
        minor_y(ax)
        panel(ax, letter, (-0.34, 1.26))
    axes[0].set_ylabel("Protein intensity [log2]")
    fig.text(0.075, 0.035,
             "filled circle: observed value   |   open circle: no measurement in that run   |   "
             "red cross: the value lc_conmed supplied to the model",
             fontsize=6.0, color="#5A5A5A", ha="left", va="bottom")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.78, bottom=0.25, wspace=0.34)
    save(fig, out, "fig13_example_proteins", cfg,
         "Four representative protein groups, contrast A vs WT, chosen by rule rather "
         "than by eye (strongest well-measured hit; a stable well-measured protein; the "
         "most significant protein with one observation on the weaker side; the most "
         "significant protein never detected in A). Filled circles are observed "
         "`layers['normalized']` values, open circles mark runs with no measurement, and "
         "the red cross is the value `lc_conmed` supplied to the model. Fold change and q "
         "are ProteoFlux's own. Panel D is the pattern behind a large share of the hit "
         "list: a very small q-value supported by no measurement in one condition.", man)


def main(argv: list[str]) -> int:
    cfg = pfqc.load_config(argv[0] if argv else None)
    out = pfqc.ensure_outdir(cfg, "pca_missingness/figures")
    style()
    a = pfqc.load_h5ad(cfg)
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    m = pfqc.matrices(a)
    pct = 100 * np.isnan(m["raw"]).mean(axis=1)
    ccm = pfqc.complete_case_mask(a)
    keep8 = names != "008"

    pcs = {}
    for key, mat, keep, pv in [
        ("centered", m["centered"], None,
         "layers['centered'] | n=3582, no filter\nProteoFlux QC fill | 15 runs"),
        ("X", m["X"], None,
         "X | n=3582, no filter\nlc_conmed imputed | 15 runs"),
        ("cc", m["normalized"][:, ccm], None,
         f"normalized | observed in all 15\nn={int(ccm.sum())} | no imputation | 15 runs"),
        ("cc_no8", m["normalized"][keep8][:, ccm], keep8,
         f"normalized | same n={int(ccm.sum())}\nno imputation | 14 runs, 008 out"),
    ]:
        g = cond if keep is None else cond[keep]
        mi = pct if keep is None else pct[keep]
        meta, sc = pfqc.pca_summary(mat, g, mi, key, n_perm=9999, seed=0)
        meta["prov_short"] = pv
        pcs[key] = (sc, meta)

    man: list[tuple[str, str]] = []
    print("figures ->", out)
    fig_pca_panels(a, cfg, out, man, pcs)
    fig_pca_missingness(a, cfg, out, man, pcs)
    fig_coverage(a, cfg, out, man)
    fig_intensity_conditions(a, cfg, out, man)
    fig_missingness_vs_significance(a, cfg, out, man)
    fig_examples(a, cfg, out, man)

    f = cfg["figures"]
    L = ["# Phase 2 diagnostic figures\n",
         f"{f.get('width_mm',180)} mm wide, {', '.join(f['formats'])} "
         f"(PNG at {f['png_dpi']} dpi), same style contract and locked palette as the "
         "phase-1 set. Every panel carries a provenance strip naming its input matrix, "
         "protein filter, protein count, missing-value treatment and the runs included.\n",
         "Run 008 is held out only in panels that say so. It is removed from no input and "
         "no table.\n",
         "| Figure | What it shows |", "|---|---|"]
    for name, cap in man:
        L.append(f"| `{name}` | {cap} |")
    (out / "FIGURES.md").write_text("\n".join(L))
    print("wrote", out / "FIGURES.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
