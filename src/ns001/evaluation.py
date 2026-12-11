"""Figures and tables for the methodological evaluation (output/methodological_evaluation/).

They compare the primary analysis with the alternatives that were considered. Nothing is
fitted here: all results come from output/statistics/ and the Biozentrum result file.

  normalisation_figure     how the two median normalisations shift each run, and where the
                           proteins measured in all runs end up after each
  missing_values_figure    what imputation does to fold changes, and how many of the
                           Biozentrum's hits rest on few measurements
  design_figure            spread within each condition, and how the standard error changes
                           between the three-condition and the pairwise model
  counts_table             significant proteins in the six analyses, before and after the
                           reporting criteria
"""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import comparison as K, config as C, figures as F, style as S

NORM_NAME = {"all_proteins": "all proteins", "common_reference": "common reference"}


def wide() -> pd.DataFrame:
    """The six analyses side by side, one row per protein and comparison (comparison.py)."""
    return K.wide(K.load_results(), K.protein_table())


def _box(ax, groups, positions, colours, width=0.6):
    bp = ax.boxplot(groups, positions=positions, widths=width, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#000000", lw=1.0), whiskerprops=dict(lw=0.7),
                    capprops=dict(lw=0.7), boxprops=dict(lw=0.7))
    for patch, c in zip(bp["boxes"], colours):
        patch.set_facecolor(c); patch.set_alpha(0.85)
    return bp


def normalisation_figure(d):
    """A: constant added to each run by each normalisation. B: median of the proteins measured
    in all 15 runs, per run, after each normalisation (the dashed line is the overall median)."""
    shifts = pd.read_csv(C.STATISTICS / "normalisation_shifts.csv").set_index("sample")
    samples, cond = d.samples, d.condition_of
    fig, axes = plt.subplots(1, 2, figsize=(S.DOUBLE_COLUMN, 2.5))
    out = {}
    for ax, letter, what in zip(axes, "AB", ("shift", "median")):
        pos = S.run_axis(samples, cond)
        for k, (norm, marker, filled) in enumerate((("all_proteins", "o", True), ("common_reference", "s", False))):
            if what == "shift":
                y = shifts.loc[samples, f"shift_{norm}"].to_numpy()
            else:
                y = d.norm[norm].loc[d.complete, samples].median().to_numpy()
            cols = [S.CONDITION_COLOURS[cond[s]] for s in samples]
            ax.scatter(pos + (k - 0.5) * 0.28, y, s=16, marker=marker, facecolor=cols if filled else "white",
                       edgecolor=cols, lw=0.4 if filled else 1.0, zorder=3)
            out[f"{what}_{norm}"] = {c: float(np.mean([v for v, s in zip(y, samples) if cond[s] == c]))
                                     for c in C.CONDITIONS}
        if what == "median":
            S.ref_line(ax, float(d.norm["all_proteins"].loc[d.complete, samples].median().median()))
        S.run_ticks(ax, pos, samples, d.run_of, cond)
        ax.set_xlabel("MS run")
    S.ref_line(axes[0], 0)
    axes[0].set_ylabel("Shift added to the run (log$_2$)")
    axes[1].set_ylabel(f"Median of the {int(d.complete.sum()):,} proteins\nmeasured in all runs (log$_2$)")
    h = S.condition_handles()
    h += [plt.Line2D([], [], marker="o", ls="", ms=4.3, mfc="#595959", mec="#595959", label="all proteins"),
          plt.Line2D([], [], marker="s", ls="", ms=4.3, mfc="white", mec="#595959", mew=1.0, label="common reference (primary)")]
    S.legend_below(fig, h)
    S.finish(fig, list(zip(axes, "AB")))
    return fig, out


def missing_values_figure(w):
    """A: limma with imputation minus proDA, log2 fold change A vs WT (all-proteins normalisation),
    by the number of runs the protein was measured in, in the condition where it was measured
    least. B: the Biozentrum's significant proteins, split by that number."""
    fig, axes = plt.subplots(1, 2, figsize=(S.DOUBLE_COLUMN, 2.5), gridspec_kw=dict(width_ratios=[1.1, 1]))
    s = w[w.contrast == "A_vs_WT"]
    diff = s.log2fc_A - s.log2fc_C
    ax = axes[0]
    groups = [diff[s.min_runs == k].dropna().to_numpy() for k in range(6)]
    _box(ax, groups, range(6), ["#BDBDBD"] * 3 + ["#7F7F7F"] * 3)
    S.ref_line(ax, 0)
    ax.set_xticks(range(6), [f"{k}\n(n={len(g):,})" for k, g in enumerate(groups)], fontsize=6.3)
    ax.set_xlabel("Runs measured (of 5), in the condition with fewer")
    ax.set_ylabel("log$_2$ fold change, A vs WT:\nlimma with imputation − proDA")
    out = {"median_difference_by_runs": {k: float(np.median(g)) for k, g in enumerate(groups)}}

    ax = axes[1]
    bottoms = np.zeros(3)
    labels = [C.LABEL[c] for c in C.CONTRASTS]
    out["biozentrum_significant"] = {}
    for low, colour, lab in ((False, "#4D4D4D", f"measured in ≥{C.MIN_RUNS}/5 runs of both"),
                             (True, "#C4C4C4", f"measured in <{C.MIN_RUNS}/5 runs of a condition")):
        n = []
        for cn in C.CONTRASTS:
            t = w[w.contrast == cn]
            sig = t.status_A.isin([K.SIG_UP, K.SIG_DOWN])
            n.append(int((sig & (~t.passes_coverage if low else t.passes_coverage)).sum()))
        ax.bar(range(3), n, bottom=bottoms, color=colour, width=0.6, label=lab)
        bottoms += n
        out["biozentrum_significant"]["few measurements" if low else "well quantified"] = dict(zip(labels, n))
    ax.set_xticks(range(3), labels)
    ax.set_ylabel("Significant proteins,\nBiozentrum analysis")
    ax.legend(loc="upper right")
    S.finish(fig, list(zip(axes, "AB")))
    return fig, out


def design_figure(d):
    """A: standard deviation of each protein within each condition (proteins measured in all
    15 runs, primary normalisation). B: standard error of the log2 fold change, pairwise model
    divided by three-condition model (primary normalisation)."""
    fig, axes = plt.subplots(1, 2, figsize=(S.DOUBLE_COLUMN, 2.4))
    sd = F.within_condition_sd(d)                  # the values quoted in section 6 of the notebook
    sds = [sd[c].to_numpy() for c in C.CONDITIONS]
    ax = axes[0]
    _box(ax, sds, range(3), [S.CONDITION_COLOURS[c] for c in C.CONDITIONS])
    ax.set_xticks(range(3), C.CONDITIONS)
    ax.set_ylabel("SD within the condition\n(log$_2$, per protein)")
    out = {"median_sd": {c: float(np.median(v)) for c, v in zip(C.CONDITIONS, sds)}}

    ax = axes[1]
    t, p = d.three_condition, d.pairwise
    ratios = []
    for cn in C.CONTRASTS:
        a = t[(t.normalisation == C.NORMALISATION) & (t.contrast == cn)].set_index("protein_id").se
        b = p[(p.normalisation == C.NORMALISATION) & (p.contrast == cn)].set_index("protein_id").se.reindex(a.index)
        r = (b / a).replace([np.inf, -np.inf], np.nan).dropna()
        ratios.append(r.to_numpy())
    _box(ax, ratios, range(3), ["#BDBDBD"] * 3)
    S.ref_line(ax, 1)
    ax.set_xticks(range(3), [C.LABEL[c] for c in C.CONTRASTS])
    ax.set_ylabel("Standard error:\npairwise ÷ three-condition")
    S.finish(fig, list(zip(axes, "AB")))
    out["median_se_ratio"] = {C.LABEL[c]: float(np.median(r)) for c, r in zip(C.CONTRASTS, ratios)}
    return fig, out


def counts_table(w) -> pd.DataFrame:
    """Significant proteins (q < 0.05 and at least twofold) in each analysis and comparison:
    all, well quantified, and well quantified without biological exclusions."""
    rows = []
    for k, (method, norm, _) in K.ANALYSES.items():
        row = {"analysis": k, "statistical method": method, "normalisation": NORM_NAME[norm]}
        for cn in C.CONTRASTS:
            s = w[w.contrast == cn]
            sig = s[f"status_{k}"].isin([K.SIG_UP, K.SIG_DOWN])
            wq = sig & s.passes_coverage
            row[C.LABEL[cn]] = f"{int(sig.sum())} / {int(wq.sum())} / {int((wq & (s.pi_rule == '')).sum())}"
        rows.append(row)
    return pd.DataFrame(rows)


FIGURES = {"normalisation": normalisation_figure, "missing_values": missing_values_figure,
           "model_design": design_figure}
