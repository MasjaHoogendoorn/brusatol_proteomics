#!/usr/bin/env python3
"""Phase 3, step 4 - the four figures for the proDA reanalysis.

Numbering continues from phase 2 (fig14-17). Style and locked palette come from
pfstyle.py and config.yaml. Every panel names its input, protein filter, protein
count, missing-value treatment and the samples included.

Figure 4 plots only measured intensities. Imputed values are never drawn as
measurements; runs with no measurement are marked on a separate "not detected"
band.
"""
from __future__ import annotations

import sys
import warnings

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import pfqc
from pfstyle import MM, fw, label_blocks, minor_x, minor_y, panel, save, style, zero_based

PROV = 5.4
SHORT = ["normA_all15", "normA_no008", "normB_all15", "normB_no008"]


def prov(ax, text, y=-0.40):
    ax.text(0.0, y, text, transform=ax.transAxes, fontsize=PROV, color="#5A5A5A",
            va="top", ha="left", linespacing=1.35)


def coverage_colour(t, cfg):
    """Evidence tier -> locked colour, from the weaker side's observation count."""
    ec = cfg["figures"]["evidence_colors"]
    em = cfg["figures"]["evidence_markers"]
    lo = t.min_observed.to_numpy()
    out = np.full(len(t), "", dtype=object)
    out[lo >= 3] = "full"
    out[(lo >= 1) & (lo <= 2)] = "weak"
    out[lo == 0] = "imputation_only"
    return out, ec, em


# --------------------------------------------------------------------------- #
def fig_normalisation(cfg, out, man, master, offs, comp):
    cc = cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    conds = cfg["conditions"]
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 70 * MM))

    ax = axes[0]
    order = [i for c in conds for i in offs.index[offs.condition == c]]
    x = np.arange(len(order))
    ax.bar(x - 0.19, offs.offset_A_proteoflux.to_numpy()[order], width=0.34,
           color="black", linewidth=0)
    ax.bar(x + 0.19, offs.offset_B_shared.to_numpy()[order], width=0.34,
           color=cfg["figures"]["secondary_grey"], linewidth=0)
    ax.axhline(0, color="black", lw=0.75)
    ax.set_xticks(x)
    ax.set_xticklabels([str(offs.loc[i, "sample"]) for i in order], rotation=90)
    ax.set_xlabel("MS run [sample]")
    ax.set_ylabel("Normalisation offset [log2]")
    ax.set_xlim(-0.7, len(order) - 0.3)
    minor_y(ax)
    for lab, c, dy in [("ProteoFlux", "black", 0.35), ("shared-protein", "#6E6E6E", -0.35)]:
        ax.text(0.03, 0.04 if dy < 0 else 0.12, lab, transform=ax.transAxes,
                fontsize=6, color=c, ha="left", va="bottom")
    i8 = [k for k, i in enumerate(order) if str(offs.loc[i, "sample"]) == "008"]
    if i8:
        ax.annotate("008", xy=(i8[0] + 0.19, offs.offset_B_shared.to_numpy()[order][i8[0]]),
                    xytext=(10, -4), textcoords="offset points", fontsize=6, color=red,
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=red, shrinkA=0, shrinkB=2))
    prov(ax, "log2 layers['lognorm'] | offsets from the\n2117 shared proteins | 15 runs", y=-0.48)
    panel(ax, "A", (-0.26, 1.16))

    ax = axes[1]
    t = master[master.contrast == "A_vs_WT"]
    tier, ec, em = coverage_colour(t, cfg)
    for k in ["full", "weak", "imputation_only"]:
        s = tier == k
        ax.plot(t.proda_normA_all15_log2fc.to_numpy()[s],
                t.proda_normB_all15_log2fc.to_numpy()[s], ls="none", marker=em[k],
                ms=2.0, mfc=ec[k], mec=ec[k], mew=0, alpha=0.8, zorder=3)
    lim = 9
    ax.plot([-lim, lim], [-lim, lim], color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xlabel("log2FC A $-$ WT, normalisation A")
    ax.set_ylabel("log2FC A $-$ WT, normalisation B")
    row = comp[(comp.contrast == "A_vs_WT") & (comp.comparison.str.startswith("proDA normA vs normB"))
               & (comp.coverage == "all proteins")].iloc[0]
    ax.text(0.03, 0.97, f"n = {int(row.n_finite)}\nmedian shift {row.median_difference:+.2f}\n"
                        f"sign agreement {row.sign_agreement_pct:.0f}%",
            transform=ax.transAxes, va="top", fontsize=6,
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.0))
    minor_x(ax); minor_y(ax)
    prov(ax, "proDA log2FC | all 3582 proteins\nNA kept, no imputation | 15 runs", y=-0.33)
    panel(ax, "B", (-0.30, 1.16))

    ax = axes[2]
    sub = comp[(comp.comparison.str.startswith("proDA normA vs normB"))
               & (comp.coverage == "all proteins")]
    xs = np.arange(len(sub))
    ax.bar(xs, sub.sign_agreement_pct.to_numpy(), width=0.55, color="black", linewidth=0)
    ax.set_xticks(xs)
    ax.set_xticklabels([c.replace("_vs_", "\nvs ") for c in sub.contrast], fontsize=6.5)
    ax.set_xlabel("Contrast")
    ax.set_ylabel("Proteins keeping their sign [%]")
    zero_based(ax, 105)
    for xi, v in zip(xs, sub.sign_agreement_pct):
        ax.text(xi, v + 2, f"{v:.0f}", ha="center", fontsize=6)
    prov(ax, "proDA log2FC, normalisation A vs B\nall 3582 proteins | 15 runs", y=-0.33)
    panel(ax, "C", (-0.34, 1.16))

    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.36, wspace=0.52)
    save(fig, out, "fig14_normalisation_sensitivity", cfg,
         "Normalisation sensitivity. (A) the per-run log2 offset each strategy applies; they "
         "agree for WT and B and diverge for the low-coverage A runs, most of all 008. "
         "(B) proDA fold changes for A vs WT under the two normalisations, coloured by how "
         "much of the weaker side was measured; the cloud sits off the identity line by a "
         "near-constant amount. (C) the share of proteins whose sign is unchanged - high for "
         "B vs WT, low for both A contrasts, because the shift is large relative to typical "
         "effect sizes.", man)


def fig_method_agreement(cfg, out, man, master, comp):
    red = cfg["figures"]["annotation_red"]
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 68 * MM))
    for ax, cn, letter in zip(axes, cfg["contrasts"], "ABC"):
        t = master[master.contrast == cn]
        tier, ec, em = coverage_colour(t, cfg)
        for k in ["full", "weak", "imputation_only"]:
            s = tier == k
            ax.plot(t.pf_log2fc.to_numpy()[s], t.proda_normA_all15_log2fc.to_numpy()[s],
                    ls="none", marker=em[k], ms=2.0, mfc=ec[k], mec=ec[k], mew=0,
                    alpha=0.8, zorder=3)
        lim = 10
        ax.plot([-lim, lim], [-lim, lim], color=red, lw=0.6, ls=(0, (3, 2)), zorder=1)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xlabel("ProteoFlux log2FC")
        row = comp[(comp.contrast == cn) & (comp.comparison.str.startswith("ProteoFlux vs proDA"))
                   & (comp.coverage == "all proteins")].iloc[0]
        ax.set_title(f"{cn.replace('_vs_',' vs ')}\nr = {row.pearson_r:.2f} | "
                     f"sign {row.sign_agreement_pct:.0f}%", fontsize=6.6, loc="left", pad=6)
        minor_x(ax); minor_y(ax)
        prov(ax, "same normalisation (A), 15 runs\nall 3582 proteins | NA kept for proDA", y=-0.30)
        panel(ax, letter, (-0.26, 1.26))
    axes[0].set_ylabel("proDA log2FC (normalisation A)")
    for k, (fx, fy) in zip(["imputation_only", "weak", "full"],
                           [(0.03, 0.90), (0.03, 0.82), (0.03, 0.74)]):
        axes[0].text(fx, fy, {"full": "both sides $\\geq$3 of 5", "weak": "weaker side 1-2 of 5",
                              "imputation_only": "one side 0 of 5"}[k],
                     transform=axes[0].transAxes, fontsize=6, color=ec[k], ha="left", va="center")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.80, bottom=0.30, wspace=0.34)
    save(fig, out, "fig15_proteoflux_vs_proda", cfg,
         "ProteoFlux against proDA on the same normalisation and the same 15 runs, so the only "
         "difference is how missing values are handled: ProteoFlux imputed them with "
         "`lc_conmed`, proDA models the dropout and keeps them as NA. Agreement is close for "
         "proteins measured on both sides and breaks down exactly where one side was never "
         "measured. The red dashed line is y = x.", man)


def fig_robustness(cfg, out, man, master, comp):
    cc = cfg["figures"]["condition_colors"]
    ec = cfg["figures"]["evidence_colors"]
    thr = float(cfg["qvalue_threshold"])
    fig, axes = plt.subplots(1, 3, figsize=(fw(cfg), 68 * MM))

    ax = axes[0]
    xs = np.arange(5)
    width = 0.26
    cols = ["#000000", "#0072B2", "#E69F00"]
    for j, cn in enumerate(cfg["contrasts"]):
        t = master[master.contrast == cn]
        n = [int(t.pf_significant.sum())] + [int(t[f"proda_{s}_significant"].sum()) for s in SHORT]
        ax.bar(xs + (j - 1) * width, n, width=width * 0.9, color=cols[j], linewidth=0)
    for j, cn in enumerate(cfg["contrasts"]):   # direct labels on the tall first group
        t = master[master.contrast == cn]
        ax.text((j - 1) * width, int(t.pf_significant.sum()) + 40,
                cn.replace("_vs_", " vs "), fontsize=5.6, color=cols[j],
                ha="center", va="bottom", rotation=90)
    ax.set_xticks(xs)
    ax.set_xticklabels(["ProteoFlux", "proDA normA\nall 15", "proDA normA\nno 008",
                        "proDA normB\nall 15", "proDA normB\nno 008"],
                       fontsize=5.4, rotation=45, ha="right")
    ax.set_xlabel("Analysis")
    ax.set_ylabel(f"Proteins with q < {thr} [count]")
    zero_based(ax, 1800)
    prov(ax, "common universe: all 3582 proteins\nBH within each analysis and contrast", y=-0.58)
    panel(ax, "A", (-0.26, 1.16))

    ax = axes[1]
    t = master[master.contrast == "A_vs_WT"]
    counts = t.n_proda_significant.value_counts().reindex(range(5), fill_value=0)
    ax.bar(counts.index, counts.to_numpy(), width=0.6, color="black", linewidth=0)
    ax.set_xticks(range(5))
    ax.set_xlabel("proDA analyses calling it significant [of 4]")
    ax.set_ylabel("Protein groups [count]")
    ax.set_yscale("symlog", linthresh=10)
    ax.set_ylim(0, 5000)
    for xi, v in zip(counts.index, counts.to_numpy()):
        ax.text(xi, v * 1.25 if v > 0 else 0.6, str(v), ha="center", fontsize=6)
    ax.set_title("A vs WT", fontsize=6.8, loc="left", pad=6)
    prov(ax, "4 proDA analyses | all 3582 proteins\nsymlog y axis", y=-0.40)
    panel(ax, "B", (-0.30, 1.16))

    ax = axes[2]
    order = ["stable effect estimate", "intermediate", "direction-unstable",
             "normalisation-sensitive", "sample-008-sensitive", "insufficient evidence",
             "not estimable"]
    short_lbl = {"stable effect estimate": "stable", "intermediate": "intermediate",
                 "direction-unstable": "direction-\nunstable",
                 "normalisation-sensitive": "normalisation-\nsensitive",
                 "sample-008-sensitive": "sample-008-\nsensitive",
                 "insufficient evidence": "insufficient\nevidence",
                 "not estimable": "not estimable"}
    tab = (master.pivot_table(index="sensitivity_label", columns="contrast",
                              values="protein_id", aggfunc="count")
           .reindex(order).fillna(0))
    y = np.arange(len(order))
    for j, cn in enumerate(cfg["contrasts"]):
        ax.barh(y + (1 - j) * 0.26, tab[cn].to_numpy(), height=0.24,
                color=cols[j], linewidth=0)
    ax.set_yticks(y)
    ax.set_yticklabels([short_lbl[o] for o in order], fontsize=5.4)
    ax.set_ylim(len(order) - 0.4, -0.6)          # first label at the top
    ax.set_xlabel("Protein groups [count]")
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, float(tab.to_numpy().max()) * 1.14)
    ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(4))
    minor_x(ax)
    prov(ax, "label definitions in PRODA_REPORT.md\nfirst matching label wins", y=-0.40)
    panel(ax, "C", (-0.52, 1.16))

    fig.subplots_adjust(left=0.075, right=0.985, top=0.90, bottom=0.42, wspace=0.70)
    save(fig, out, "fig16_statistical_robustness", cfg,
         "Statistical robustness over a common testing universe of all 3582 protein groups, "
         "with BH applied inside each analysis and contrast separately. (A) how many proteins "
         "each analysis calls significant - reported for completeness, not as a measure of "
         "model quality. (B) how many of the four proDA analyses agree, for A vs WT. "
         "(C) the descriptive sensitivity labels; the first matching label wins, so the "
         "categories do not overlap.", man)


def fig_examples(cfg, out, man, master, a):
    cc = cfg["figures"]["condition_colors"]
    red = cfg["figures"]["annotation_red"]
    conds = cfg["conditions"]
    m = pfqc.matrices(a)
    norm = m["normalized"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = [s.split("_")[0] for s in a.obs_names.astype(str)]
    order = [i for c in conds for i in range(a.n_obs) if cond[i] == c]
    ids = pd.Index(a.var_names.astype(str))
    t = master[master.contrast == "A_vs_WT"].set_index("protein_id").reindex(ids)

    def pick(mask, by, largest=True):
        c = np.flatnonzero(mask & np.isfinite(by))
        if c.size == 0:
            return None
        return c[np.argsort(by[c])[-1 if largest else 0]]

    # the most robust finding available: significant in as many proDA analyses as any
    # protein manages, breaking ties on effect size
    best_n = int(t.n_proda_significant.max())
    chosen = [
        (f"Significant in {best_n} of 4 proDA analyses", pick(
            (t.n_proda_significant == best_n).to_numpy(),
            np.abs(t.proda_normA_all15_log2fc.to_numpy()))),
        ("Normalisation-sensitive", pick(
            (t.sensitivity_label == "normalisation-sensitive").to_numpy(),
            np.abs(t.norm_sensitivity.to_numpy()))),
        ("Sample-008-sensitive", pick(
            (t.sensitivity_label == "sample-008-sensitive").to_numpy(),
            np.abs(t.sample008_sensitivity_normA.to_numpy()))),
        ("ProteoFlux only, not proDA", pick(
            t.pf_significant.to_numpy() & (t.n_proda_significant == 0).to_numpy(),
            -t.pf_qvalue.to_numpy(), largest=True)),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(fw(cfg), 78 * MM))
    floor = np.nanmin(norm) - 1.6
    for ax, (title, idx), letter in zip(axes, chosen, "ABCD"):
        if idx is None:
            ax.set_axis_off(); continue
        for k, i in enumerate(order):
            v = norm[i, idx]
            if np.isfinite(v):
                ax.plot(k, v, ls="none", marker="o", ms=4, mfc=cc[cond[i]], mec="white", mew=0.4)
            else:
                ax.plot(k, floor, ls="none", marker="o", ms=4, mfc="white",
                        mec=cc[cond[i]], mew=0.7)
        ax.axhline(floor + 0.9, color="#CCCCCC", lw=0.6, ls=(0, (2, 2)))
        ax.text(len(order) - 0.3, floor + 1.25, "not detected", fontsize=5.4,
                color="#6E6E6E", ha="right", va="bottom")
        ax.set_xticks(np.arange(len(order)))
        ax.set_xticklabels([names[i] for i in order], rotation=90)
        ax.set_xlim(-0.8, len(order) - 0.2)
        ax.set_ylim(floor - 1.0, np.nanmax(norm[:, idx]) + 1.2)
        ax.set_xlabel("MS run [sample]")
        gene = str(a.var["GENE_NAMES"].iloc[idx]).split(";")[0][:16]
        ax.set_title(f"{title}\n{gene}", fontsize=6.3, loc="left", pad=8)
        r = t.iloc[idx]
        ax.text(0.03, 0.16,
                f"ProteoFlux  {r.pf_log2fc:+.2f}  q={r.pf_qvalue:.1e}\n"
                f"proDA normA {r.proda_normA_all15_log2fc:+.2f}  q={r.proda_normA_all15_qvalue:.1e}\n"
                f"proDA normB {r.proda_normB_all15_log2fc:+.2f}  q={r.proda_normB_all15_qvalue:.1e}\n"
                f"proDA no008 {r.proda_normA_no008_log2fc:+.2f}  q={r.proda_normA_no008_qvalue:.1e}\n"
                f"{int(r.unique_peptides)} precursors",
                transform=ax.transAxes, va="bottom", fontsize=5.2)
        label_blocks(ax, order, cond, cc, y=1.015)
        minor_y(ax)
        panel(ax, letter, (-0.34, 1.30))
    axes[0].set_ylabel("Measured protein intensity [log2]")
    fig.text(0.075, 0.03,
             "Only measured values are plotted (layers['normalized'], normalisation A). "
             "Open circles mark runs with no measurement; imputed values are never shown.",
             fontsize=6.0, color="#5A5A5A", ha="left", va="bottom")
    fig.subplots_adjust(left=0.075, right=0.99, top=0.76, bottom=0.24, wspace=0.36)
    save(fig, out, "fig17_representative_proteins", cfg,
         "Four protein groups chosen by rule from the A vs WT contrast: the largest effect "
         "among those significant in the greatest number of proDA analyses any protein "
         "achieves; the most normalisation-sensitive; the most sample-008-sensitive; and the "
         "ProteoFlux hit with the smallest q-value that no proDA analysis calls significant. Points are measured "
         "values only; open circles mark runs with no measurement. Imputed values are not "
         "drawn, which is why panel D looks sparse - that sparsity is the explanation for the "
         "disagreement.", man)


def main(argv: list[str]) -> int:
    cfg = pfqc.load_config(argv[0] if argv else None)
    base = cfg["output_dir"] / "proda"
    out = pfqc.ensure_outdir(cfg, "proda/figures")
    style()
    a = pfqc.load_h5ad(cfg)
    master = pd.read_csv(base / "integrated_results.csv.gz", dtype={"protein_id": str})
    comp = pd.read_csv(base / "method_comparison.csv")
    offs = pd.read_csv(base / "normalisation" / "normalisation_offsets.csv",
                       dtype={"sample": str})
    man: list[tuple[str, str]] = []
    print("figures ->", out)
    fig_normalisation(cfg, out, man, master, offs, comp)
    fig_method_agreement(cfg, out, man, master, comp)
    fig_robustness(cfg, out, man, master, comp)
    fig_examples(cfg, out, man, master, a)
    f = cfg["figures"]
    L = ["# proDA reanalysis figures\n",
         f"{f.get('width_mm',180)} mm wide, {', '.join(f['formats'])} (PNG at "
         f"{f['png_dpi']} dpi), same style contract and locked palette as the earlier sets.\n",
         "Evidence colours follow the locked scale: black = both sides at least 3 of 5 "
         "observed, blue = weaker side 1-2 of 5, amber = one side 0 of 5.\n",
         "| Figure | What it shows |", "|---|---|"]
    for name, cap in man:
        L.append(f"| `{name}` | {cap} |")
    (out / "FIGURES.md").write_text("\n".join(L))
    print("wrote", out / "FIGURES.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
