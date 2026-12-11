"""The figures of the notebook. The primary analysis is median normalisation on a common
reference (the 2,117 proteins measured in all 15 runs), three-condition proDA without
imputation and Benjamini-Hochberg adjustment.

  Figure 1  Proteome coverage and measurement quality (measured data, no normalisation).
  Figure 2  Effect of normalisation on the sample profiles: reference-protein intensities and
            PCA, each before and after both median normalisations.
  Figure 3  Effect of normalisation on the fold changes: MA plots of three-condition proDA under
            both median normalisations, with their running medians overlaid.
  Figure 4  Volcano plots of three-condition (primary) and pairwise (sensitivity) proDA after
            the reporting criteria.
  Figure 5  The retained findings: measured abundance (row z-scores) and model-estimated
            log2 fold changes in all three comparisons (two aligned heatmaps).
  Figure 6  The acyl-CoA synthetases PF3D7_0401900 and PF3D7_1479000.
  Supplementary Figure 1  The volcano plots of Figure 4 without the reporting criteria.

Each function takes ns001.data.load() and returns (figure, numbers); `numbers` holds the
values the captions quote. The shared style is in style.py.
"""
from __future__ import annotations

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle

from . import config as C, results as R, style as S

ACS = {"Q8I0V8": "PF3D7_0401900", "Q7KQL7;Q9U8K3": "PF3D7_1479000", "O96230": "PF3D7_0215000"}
ACS_FIGURE = ("Q8I0V8", "Q7KQL7;Q9U8K3")          # Figure 6


def _minus(s):
    return s.replace("-", "−")


def _ticks(ax, axis, values, fmt="{:g}"):
    labels = [_minus(fmt.format(v)) for v in values]
    (ax.set_xticks if axis == "x" else ax.set_yticks)(values, labels)


def _first(s):
    return str(s).split(";")[0]


def findings(d):
    """The retained findings: significant, well quantified and not a biological exclusion.
    One row per protein and comparison, A vs WT first, each sorted by absolute log2 fold
    change (largest first)."""
    r = d.results
    f = r[(r.result == R.RESULT_LABELS[0]) & (r.biological_exclusion == "")]
    order = {C.LABEL[cn]: i for i, cn in enumerate(C.CONTRASTS)}
    f = f.assign(_o=f.comparison.map(order), _a=-f.log2fc.abs())
    return f.sort_values(["_o", "_a"]).drop(columns=["_o", "_a"])


def pca(d, normalisation=C.NORMALISATION):
    """PCA of the proteins measured in all 15 runs, before normalisation ("input": log2 of the
    input intensities) or after one of the normalisations: each protein is centred on its mean
    over the runs and not scaled (all are log2 intensities); nothing is imputed. The three
    matrices differ only by one constant per run. Each component's sign is set so that its
    protein loadings sum to a positive value: a higher score means higher intensities on average."""
    mat = d.log2 if normalisation == "input" else d.norm[normalisation]
    m = mat.loc[d.complete, d.samples]
    x = (m.T - m.T.mean()).to_numpy()
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    sign = np.where(vt.sum(axis=1) < 0, -1.0, 1.0)
    scores = pd.DataFrame(u * s * sign, index=d.samples).iloc[:, :2]
    return scores, s ** 2 / (s ** 2).sum(), int(len(m))


PCA_LABEL_FACTOR = 3     # runs further than this many times the median distance from the median position are labelled


def unusual_runs(scores):
    """Runs further from the median position of all runs (PC1, PC2) than PCA_LABEL_FACTOR
    times the median distance: the runs labelled in Figure 2d-f."""
    med = scores[[0, 1]].median()
    dist = np.hypot(scores[0] - med[0], scores[1] - med[1])
    return list(dist.index[dist > PCA_LABEL_FACTOR * dist.median()])


def within_condition_sd(d):
    """Per protein and condition, the SD (n - 1) of the normalised log2 intensity over the five
    runs of the condition; proteins measured in all 15 runs, primary normalisation. Shown in the
    methodological evaluation; quoted in the notebook (section 6)."""
    m = d.norm[C.NORMALISATION].loc[d.complete]
    return pd.DataFrame({c: m[d.runs(c)].std(axis=1) for c in C.CONDITIONS})


# ------------------------------------------------------------------ Figure 1
def figure1(d):
    """Measured data only (log2 of the input intensities; no normalisation, no model).
    a proteins quantified per run; b share of runs with a measurement, by abundance decile;
    c SD of the log2 ratio between every pair of runs over the proteins measured in all runs."""
    samples, cond = d.samples, d.condition_of
    colours = [S.CONDITION_COLOURS[cond[s]] for s in samples]
    pos = S.run_axis(samples, cond)
    fig = plt.figure(figsize=(S.DOUBLE_COLUMN, 90 * S.MM))
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.975), w_pad=0.03, h_pad=0.03)   # room for the panel letters
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1])      # a above b on the left; c spans both rows
    out = {}

    # a: proteins per run
    ax_a = fig.add_subplot(gs[0, 0])
    n = d.detected.sum()
    ax_a.bar(pos, n.values, width=0.72, color=colours, lw=0)
    nc = int(d.complete.sum())
    S.ref_line(ax_a, nc)
    ax_a.text(pos[-1] + 0.9, nc, f"{nc:,} measured\nin all runs", ha="left", va="center", fontsize=S.SMALL_FONT,
              color=S.NOTE_GREY, clip_on=False)
    ax_a.set_ylim(0, 3600)
    ax_a.set_yticks([0, 1000, 2000, 3000], ["0", "1,000", "2,000", "3,000"])
    ax_a.set_xlim(pos[0] - 0.7, pos[-1] + 0.7)
    S.run_ticks(ax_a, pos, samples, d.run_of)
    ax_a.set_xlabel("MS run")
    ax_a.set_ylabel("Proteins quantified")
    out["proteins_per_run"] = {d.run_of[s]: int(n[s]) for s in samples}
    out["proteins_per_run_mean"] = {c: float(n[d.runs(c)].mean()) for c in C.CONDITIONS}
    out["n_proteins"], out["n_complete"] = int(len(d.detected)), nc

    # b: share of runs with a measurement, by abundance decile (input intensities)
    ax_b = fig.add_subplot(gs[1, 0])
    abundance = d.log2[samples].mean(axis=1)          # mean over the runs that measured it
    decile = pd.qcut(abundance, 10, labels=False) + 1
    share = {c: d.detected[d.runs(c)].mean(axis=1).groupby(decile).mean() * 100 for c in C.CONDITIONS}
    for c in C.CONDITIONS:
        ax_b.plot(share[c].index, share[c].values, "-o", color=S.CONDITION_COLOURS[c], ms=2.8, lw=0.9,
                  mec="white", mew=0.3, zorder=3)
    ax_b.set_ylim(0, 104); ax_b.set_yticks([0, 25, 50, 75, 100])
    ax_b.set_xlim(0.5, 10.5); ax_b.set_xticks(range(1, 11))
    ax_b.set_xlabel("Abundance decile (1 = lowest)")
    ax_b.set_ylabel("Runs with a\nmeasurement (%)")
    out["measured_share_lowest_decile"] = {c: float(share[c].iloc[0]) for c in C.CONDITIONS}
    out["measured_share_highest_decile"] = {c: float(share[c].iloc[-1]) for c in C.CONDITIONS}
    out["proteins_per_decile"] = sorted(set(decile.value_counts().tolist()))

    # c: difference between runs (lower triangle, without the diagonal)
    ax_c = fig.add_subplot(gs[:, 1])
    m = d.log2.loc[d.complete, samples]          # input intensities; a per-run shift cancels in the ratio
    k = len(samples)
    sd = np.full((k, k), np.nan)
    for i in range(k):
        for j in range(i):
            sd[i, j] = float((m.iloc[:, i] - m.iloc[:, j]).std())
    im = ax_c.imshow(np.ma.masked_invalid(sd[1:, :-1]), cmap=S.SEQUENTIAL_MAP.with_extremes(bad="white"),
                     interpolation="none", vmin=0)
    for b in (4.5, 9.5):   # white gaps between the conditions
        ax_c.axvline(b, color="white", lw=1.6)
        ax_c.axhline(b - 1, color="white", lw=1.6)
    KEY_GAP, KEY_WIDTH = 0.12, 0.3             # condition keys along both axes, in cells
    for j, s in enumerate(samples[:-1]):
        ax_c.add_patch(Rectangle((j - 0.5, k - 1.5 + KEY_GAP), 1, KEY_WIDTH, color=S.CONDITION_COLOURS[cond[s]],
                                 lw=0, clip_on=False))
    for i, s in enumerate(samples[1:]):
        ax_c.add_patch(Rectangle((-0.5 - KEY_GAP - KEY_WIDTH, i - 0.5), KEY_WIDTH, 1,
                                 color=S.CONDITION_COLOURS[cond[s]], lw=0, clip_on=False))
    ax_c.set_xticks(range(k - 1), [d.run_of[s] for s in samples[:-1]], rotation=90, fontsize=S.SMALL_FONT)
    ax_c.set_yticks(range(k - 1), [d.run_of[s] for s in samples[1:]], fontsize=S.SMALL_FONT)
    ax_c.tick_params(length=0)
    for sp in ax_c.spines.values():
        sp.set_visible(False)
    ax_c.set_xlabel("MS run"); ax_c.set_ylabel("MS run")
    cb = fig.colorbar(im, ax=ax_c, fraction=0.04, pad=0.02, shrink=0.7, aspect=24)
    cb.set_label("SD of log$_2$ ratio between runs", fontsize=S.TICK_FONT)
    cb.outline.set_linewidth(S.LINE); cb.ax.tick_params(width=S.LINE, length=1.5, labelsize=S.SMALL_FONT)

    groups = {"within WT": [], "within A": [], "within B": [], "between conditions": []}
    for i in range(k):
        for j in range(i):
            a, b = samples[i], samples[j]
            groups[f"within {cond[a]}" if cond[a] == cond[b] else "between conditions"].append(sd[i, j])
    out["run_difference_median"] = {g: float(np.median(v)) for g, v in groups.items()}
    full = np.where(np.isnan(sd), sd.T, sd)
    mean_sd = pd.Series(np.nanmean(full, axis=0), index=[d.run_of[s] for s in samples])
    out["mean_difference_per_run"] = mean_sd.to_dict()
    out["most_different_run"] = mean_sd.idxmax()

    ax_c.set_anchor("N")                       # top edge level with a
    fig.align_ylabels([ax_a, ax_b])
    S.legend_below(fig, [Patch(color=S.CONDITION_COLOURS[c], label=c) for c in C.CONDITIONS])
    for _ in range(3):      # run labels clear of the keys: the gap follows the cell size set by the layout
        fig.canvas.draw()
        cell_pt = ax_c.get_window_extent().width / (k - 1) * 72 / fig.dpi
        ax_c.tick_params(pad=(KEY_GAP + KEY_WIDTH) * cell_pt + 1.5)
    let_a, let_b, _ = S.finish(fig, [(ax_a, "a"), (ax_b, "b"), (ax_c, "c")])
    x0 = min(let_a.get_position()[0], let_b.get_position()[0])   # a and b in one column
    let_a.set_x(x0); let_b.set_x(x0)
    return fig, out


# ------------------------------------------------------------------ Figure 2
NORM_TITLE = {"input": "Input (no normalisation)", "all_proteins": "All-protein median",
              "common_reference": "Common-reference median (primary)"}


def _pca_panel(ax, d, normalisation):
    scores, ve, n = pca(d, normalisation)
    for c in C.CONDITIONS:
        rs = d.runs(c)
        ax.scatter(scores.loc[rs, 0], scores.loc[rs, 1], s=S.POINT + 4, color=S.CONDITION_COLOURS[c],
                   edgecolor="white", lw=0.3, zorder=3)
    ax.set_xlabel(f"PC1 ({ve[0] * 100:.0f}% of variance)")
    ax.set_ylabel(f"PC2 ({ve[1] * 100:.0f}% of variance)")
    S.ref_line(ax, 0); S.ref_line(ax, 0, axis="v")
    ax.set_box_aspect(1)
    return scores, ve, n


def _square_limits(ax, scores, span):
    """Equal x and y ranges of `span` units, centred on the runs: with a square panel, one unit
    has the same length on both axes."""
    cx = (scores[0].min() + scores[0].max()) / 2; cy = (scores[1].min() + scores[1].max()) / 2
    ax.set_xlim(cx - span / 2, cx + span / 2); ax.set_ylim(cy - span / 2, cy + span / 2)


def figure2(d):
    """a-c log2 intensities of the proteins measured in all 15 runs, per run: input, and after each
    of the two median normalisations. d-f PCA of the same proteins in the same three states
    (identical protein set, centring and scaling; no model)."""
    samples, cond = d.samples, d.condition_of
    colours = [S.CONDITION_COLOURS[cond[s]] for s in samples]
    pos = S.run_axis(samples, cond, gap=0.6)
    fig = plt.figure(figsize=(S.DOUBLE_COLUMN, 108 * S.MM))
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.975), h_pad=0.04, w_pad=0.03)
    gs = fig.add_gridspec(2, 3, height_ratios=[0.9, 1])
    names = ["input", *C.NORMALISATIONS]
    out = {}

    # a-c: distributions of the reference proteins
    mats = {"input": d.log2, **{n: d.norm[n] for n in C.NORMALISATIONS}}
    box = dict(widths=0.62, showfliers=False, patch_artist=True, whis=1.5,
               whiskerprops=dict(lw=S.LINE, color="#000000"), capprops=dict(lw=0),
               medianprops=dict(lw=0.9, color="#000000"))
    axes_top = []
    for k, name in enumerate(names):
        ax = fig.add_subplot(gs[0, k], sharey=axes_top[0] if axes_top else None)
        v = mats[name].loc[d.complete, samples]
        bp = ax.boxplot([v[s] for s in samples], positions=pos, **box)
        for patch, c in zip(bp["boxes"], colours):
            patch.set(facecolor="white" if name == "input" else c, edgecolor=c if name == "input" else "#000000",
                      lw=0.7 if name == "input" else S.LINE)
        med = v.median()
        S.ref_line(ax, float(med.median()))
        ax.set_xlim(pos[0] - 0.7, pos[-1] + 0.7)
        S.run_ticks(ax, pos, samples, d.run_of)
        ax.set_title(NORM_TITLE[name], loc="left", x=0.05 if k else 0)     # b, c: clear of the letter
        ax.set_xlabel("MS run")
        ax.yaxis.set_major_locator(plt.MultipleLocator(5))
        if k:
            ax.tick_params(labelleft=False)
        else:
            ax.set_ylabel("log$_2$ intensity,\nreference proteins")
        out[f"reference_median_{name}"] = {d.run_of[s]: float(med[s]) for s in samples}
        axes_top.append(ax)

    # d-f: PCA in the same three states; e and f share one scale, d (spread over a much larger
    # range by the per-run offsets) has its own
    axes_pca, pcs = [], {}
    for k, name in enumerate(names):
        ax = fig.add_subplot(gs[1, k])
        scores, ve, n_pca = _pca_panel(ax, d, name)
        pcs[name] = (ax, scores)
        axes_pca.append(ax)
        out[f"pca_variance_{name}"] = [float(v) for v in ve[:3]]
        out[f"pca_scores_{name}"] = {d.run_of[s]: (float(scores.loc[s, 0]), float(scores.loc[s, 1])) for s in samples}
        out[f"pca_labelled_{name}"] = [d.run_of[s] for s in unusual_runs(scores)]
    out["pca_proteins"] = n_pca
    rng = lambda sc: max(np.ptp(sc[0]), np.ptp(sc[1]))
    span_norm = 1.2 * max(rng(pcs[n][1]) for n in C.NORMALISATIONS)
    for name, (ax, scores) in pcs.items():
        _square_limits(ax, scores, 1.2 * rng(scores) if name == "input" else span_norm)
        step = 50 if name == "input" else 20
        ax.xaxis.set_major_locator(plt.MultipleLocator(step)); ax.yaxis.set_major_locator(plt.MultipleLocator(step))
    out["pca_span"] = {"input": 1.2 * rng(pcs["input"][1]), "normalised": span_norm}

    h = [Patch(color=S.CONDITION_COLOURS[c], label=c) for c in C.CONDITIONS]
    h += [Patch(facecolor="white", edgecolor="#595959", lw=0.7, label="Input (open boxes)"),
          plt.Line2D([], [], color=S.REF_GREY, lw=S.REF_LINE, ls=S.REF_DASH, label="Median over runs")]
    S.legend_below(fig, h)
    fig.canvas.draw(); fig.set_layout_engine("none")
    for name, (ax, scores) in pcs.items():      # labels: the unusual runs only (all runs: tables/runs.csv)
        S.place_tags(ax, [(scores.loc[s, 0], scores.loc[s, 1], d.run_of[s]) for s in unusual_runs(scores)],
                     avoid_xy=list(zip(scores[0], scores[1])))
    S.finish(fig, list(zip(axes_top + axes_pca, "abcdef")))
    return fig, out


# ------------------------------------------------------------------ Figure 3
MA_WINDOW = 201          # proteins in the running median
MA_NAMES = {"all_proteins": "All-protein median", "common_reference": "Common-reference median (primary)"}
MA_TREND = {"all_proteins": S.OKABE_ITO["vermillion"], "common_reference": "#000000"}
MA_COVERAGE = [mcolors.to_hex(S.SEQUENTIAL_MAP(v)) for v in np.linspace(0.18, 1.0, 6)]


def ma_table(d, normalisation, cn):
    """One row per protein with an estimate in comparison `cn` of the three-condition proDA
    fit on `normalisation`: x, mean normalised log2 intensity over the measured runs of the
    two compared conditions; y, log2 fold change; cov, fewest runs measured in either
    condition. Proteins measured in neither compared condition have no x and are left out."""
    a, b = C.PAIRS[cn]
    t = d.three_condition
    fit = t[(t.normalisation == normalisation) & (t.contrast == cn)].set_index("protein_id")
    runs = d.results[d.results.comparison == C.LABEL[cn]].set_index("protein_id").loc[fit.index]
    m = pd.DataFrame({"x": d.norm[normalisation].loc[fit.index, d.runs(a) + d.runs(b)].mean(axis=1),
                      "y": fit.log2fc,
                      "cov": np.minimum(runs[f"runs_{a}"], runs[f"runs_{b}"]).astype(int)})
    return m.dropna()


def running_median(m, window=MA_WINDOW):
    s = m.sort_values("x")
    return s.x.rolling(window, center=True).median(), s.y.rolling(window, center=True).median()


def figure3(d):
    """MA plots. Rows: a-c all-protein median normalisation; d-f common-reference median
    normalisation (primary); g-i the two running medians overlaid. Columns: the three comparisons.
    Points are coloured by the fewest runs in which the protein was measured in either of the
    two compared conditions."""
    tabs = {(n, cn): ma_table(d, n, cn) for n in C.NORMALISATIONS for cn in C.CONTRASTS}
    allx = pd.concat([t.x for t in tabs.values()]); ally = pd.concat([t.y for t in tabs.values()])
    xlim = (np.floor(allx.min()), np.ceil(allx.max())); ylim = float(np.ceil(ally.abs().max() + 0.2))
    fig = plt.figure(figsize=(S.DOUBLE_COLUMN, 150 * S.MM))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.8])
    axes = np.array([[fig.add_subplot(gs[i, j]) for j in range(3)] for i in range(3)])
    out = {"window": MA_WINDOW, "stats": {}}
    for i, n in enumerate(C.NORMALISATIONS):
        for j, cn in enumerate(C.CONTRASTS):
            ax, m = axes[i, j], tabs[(n, cn)]
            for k in range(6):
                u = m[m["cov"] == 5 - k]
                ax.scatter(u.x, u.y, s=2.0, color=MA_COVERAGE[5 - k], lw=0, rasterized=True, zorder=2)
            tx, ty = running_median(m)
            for a_ in (ax, axes[2, j]):
                a_.plot(tx, ty, color=MA_TREND[n], lw=1.0, zorder=4)
            S.ref_line(ax, 0)
            ax.set_xlim(*xlim); ax.set_ylim(-ylim, ylim)
            ax.xaxis.set_major_locator(plt.MultipleLocator(5))
            if i == 0:
                ax.set_title(C.LABEL[cn], fontweight="bold")
            if j == 0:
                ax.set_ylabel(f"log$_2$ fold change\n{MA_NAMES[n].lower()}")
            else:
                ax.tick_params(labelleft=False)
            q = pd.qcut(m.x, 5, labels=False)
            out["stats"][(n, cn)] = {
                "n": int(len(m)), "median": float(m.y.median()),
                "median_measured_in_all": float(m[m["cov"] == 5].y.median()),
                "median_by_quintile": m.groupby(q).y.median().tolist(),
                "iqr_by_quintile": m.groupby(q).y.agg(lambda v: v.quantile(.75) - v.quantile(.25)).tolist()}
    for j, cn in enumerate(C.CONTRASTS):
        a, b = C.PAIRS[cn]
        ax = axes[2, j]
        S.ref_line(ax, 0)
        ax.set_xlim(*xlim); ax.set_ylim(-1.0, 1.0)
        ax.xaxis.set_major_locator(plt.MultipleLocator(5))
        ax.set_xlabel(f"Mean log$_2$ intensity, {a} and {b} runs")
        if j == 0:
            ax.set_ylabel("Running median of\nlog$_2$ fold change")
        else:
            ax.tick_params(labelleft=False)
        out["not_plotted", cn] = int((d.three_condition.normalisation == C.NORMALISATION).sum() // 3
                                     - len(tabs[(C.NORMALISATION, cn)]))
    fig.align_ylabels(axes[:, 0])
    h = [plt.Line2D([], [], marker="o", ls="", ms=3.4, mfc=MA_COVERAGE[k], mec="none", label=str(k)) for k in range(6)]
    h += [plt.Line2D([], [], color=MA_TREND[n], lw=1.0, label=f"Running median, {MA_NAMES[n][0].lower()}{MA_NAMES[n][1:]}")
          for n in C.NORMALISATIONS]
    leg = S.legend_below(fig, h, ncol=8)
    leg.set_title(f"Fewest runs measured in either condition (of 5); running median over {MA_WINDOW} proteins",
                  prop={"size": S.FONT})
    S.finish(fig, list(zip(axes.ravel(), "abcdefghi")))
    return fig, out


# ------------------------------------------------------------------ Figure 4, Supplementary Figure 1
DESIGNS = {"three_condition": "Three-condition proDA\n(primary analysis)",
           "pairwise": "Pairwise proDA\n(sensitivity analysis)"}
VOLCANO_LABELS = {"A_vs_WT": [], "B_vs_WT": [], "A_vs_B": ["Q8I0V8", "Q7KQL7;Q9U8K3"]}   # the two A vs B candidates


def design_table(d):
    """Both proDA designs on the primary normalisation, one row per protein and comparison, with
    the reporting criteria of d.results (coverage and biological exclusion are properties of the
    protein, not of the model). Fold changes and q-values are the stored fits, never recomputed."""
    crit = d.results[["protein_id", "comparison", "runs_WT", "runs_A", "runs_B", "well_quantified",
                      "biological_exclusion"]]
    p = d.pairwise[d.pairwise.normalisation == C.NORMALISATION]
    p = p.assign(comparison=p.contrast.map(C.LABEL))[["protein_id", "comparison", "log2fc", "qvalue"]]
    p = p.merge(crit, on=["protein_id", "comparison"], how="left", validate="one_to_one")
    assert len(p) == len(d.results) and p.well_quantified.notna().all()
    p["significant"] = (p.qvalue < C.Q_CUTOFF) & (p.log2fc.abs() >= C.FC_CUTOFF)
    t = d.results[["protein_id", "comparison", "log2fc", "qvalue", "significant"]].merge(crit)
    return {"three_condition": t, "pairwise": p}


def _volcano_ranges(tables):
    allt = pd.concat(tables.values())
    return float(np.ceil(allt.log2fc.abs().max() + 0.5)), float(np.ceil(-np.log10(allt.qvalue.min()) + 0.5))


def _volcano(d, filtered):
    """Three-condition (top) and pairwise (bottom) proDA, same normalisation, axes and styling.
    filtered (Figure 4): only proteins measured in >= 3 of 5 runs of both conditions and not on
    the exclusion list (the reporting criteria); otherwise (Supplementary Figure 1) all
    proteins, marked by criterion. Only the two A vs B acyl-CoA synthetases are labelled."""
    tables = design_table(d)
    span, top = _volcano_ranges(tables)          # the same in Figure 4 and Supplementary Figure 1
    fig = plt.figure(figsize=(S.DOUBLE_COLUMN, 112 * S.MM))
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.975), h_pad=0.06)
    gs = fig.add_gridspec(2, 3)
    axes = np.empty((2, 3), dtype=object)
    for i in range(2):
        for j in range(3):
            axes[i, j] = fig.add_subplot(gs[i, j], sharex=axes[0, 0] if i or j else None,
                                         sharey=axes[0, 0] if i or j else None)
    out = {"span": span, "top": top}
    for i, (design, tab) in enumerate(tables.items()):
        for j, cn in enumerate(C.CONTRASTS):
            ax, (a, b) = axes[i, j], C.PAIRS[cn]
            t = tab[tab.comparison == C.LABEL[cn]].set_index("protein_id")
            passes = t.well_quantified & (t.biological_exclusion == "")
            if filtered:
                t, passes = t[passes], passes[passes]
            y = -np.log10(t.qvalue)
            sig = t.significant
            ax.scatter(t.log2fc[~sig], y[~sig], s=S.POINT_SMALL, color=S.BACKGROUND_GREY, lw=0, rasterized=True, zorder=2)
            colour = np.where(t.log2fc > 0, S.CONDITION_COLOURS[a], S.CONDITION_COLOURS[b])
            groups = [(sig & passes, "o", True)]
            if not filtered:
                excl = t.biological_exclusion != ""
                groups += [(sig & ~t.well_quantified & ~excl, "o", False), (sig & excl, "D", False)]
            for mk, marker, filled in groups:
                mk = mk.to_numpy()
                ax.scatter(t.log2fc[mk], y[mk], s=S.POINT * (0.8 if marker == "o" else 0.55), marker=marker,
                           facecolor=colour[mk] if filled else "white", edgecolor="white" if filled else colour[mk],
                           lw=0.25 if filled else 0.7, zorder=4)
            S.ref_line(ax, -np.log10(C.Q_CUTOFF))
            for gx in (-C.FC_CUTOFF, C.FC_CUTOFF):
                S.ref_line(ax, gx, axis="v")
            ax.set_xlim(-span, span); ax.set_ylim(0, top)
            n_f = int((sig & passes).sum())
            n_sig = n_f if filtered else int(sig.sum())
            ax.text(0.97, 0.97, f"{len(t):,} proteins\n{n_sig} significant", transform=ax.transAxes, ha="right",
                    va="top", fontsize=S.SMALL_FONT, linespacing=1.15)
            if i == 0:
                ax.set_title(C.LABEL[cn], loc="left", fontweight="bold", x=0.08)
            if i == 1:
                ax.set_xlabel(f"log$_2$ fold change, {a} / {b}")
            else:
                ax.tick_params(labelbottom=False)
            if j == 0:
                ax.set_ylabel("\n\n$−$log$_{10}$ q (BH-adjusted p)")    # two blank lines: room for the row name
            else:
                ax.tick_params(labelleft=False)
            out[design, cn] = {"shown": int(len(t)), "significant": int(sig.sum()), "findings": n_f,
                               f"higher_in_{a}": int((sig & passes & (t.log2fc > 0)).sum()),
                               f"higher_in_{b}": int((sig & passes & (t.log2fc < 0)).sum())}
    axes[0, 0].yaxis.set_major_locator(plt.MultipleLocator(1))
    _ticks(axes[1, 0], "x", np.arange(-2 * np.floor(span / 2), span, 2))
    h = S.condition_handles(label="Higher in {}")
    if not filtered:
        h += [plt.Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec="#595959", mew=0.7,
                         label=f"Measured in <{C.MIN_RUNS} of 5 runs of a condition"),
              plt.Line2D([], [], marker="D", ls="", ms=2.6, mfc="white", mec="#595959", mew=0.7,
                         label="Biological exclusion")]
    h += [plt.Line2D([], [], marker="o", ls="", ms=2.2, mfc=S.BACKGROUND_GREY, mec="none", label="Not significant")]
    S.legend_below(fig, h)
    fig.canvas.draw(); fig.set_layout_engine("none")
    inv = fig.transFigure.inverted()
    for i, (design, tab) in enumerate(tables.items()):
        ax0 = axes[i, 0]
        p = ax0.get_position()
        x0 = inv.transform(ax0.yaxis.label.get_window_extent())[0, 0]
        fig.text(x0, (p.y0 + p.y1) / 2, DESIGNS[design], rotation=90, ha="left", va="center", fontsize=S.FONT,
                 fontweight="bold" if design == "three_condition" else "normal", multialignment="center")
        for j, cn in enumerate(C.CONTRASTS):       # ring and name the acyl-CoA synthetases (significant or not)
            ax = axes[i, j]
            t = tab[tab.comparison == C.LABEL[cn]].set_index("protein_id")
            if filtered:
                t = t[t.well_quantified & (t.biological_exclusion == "")]
            acs = [p_ for p_ in VOLCANO_LABELS[cn] if p_ in t.index]
            y = -np.log10(t.qvalue)
            ax.scatter(t.log2fc[acs], y[acs], s=S.POINT * 2.4, facecolor="none", edgecolor="#000000", lw=0.6, zorder=5)
            near = t.significant | (y > 0.6 * -np.log10(C.Q_CUTOFF))
            for a_ in S.place_labels(ax, [(float(t.log2fc[p_]), float(y[p_]), f"{ACS[p_]}\nAcyl-CoA synthetase")
                                          for p_ in acs],
                                     avoid_xy=list(zip(t.log2fc[near], y[near])), margin=4, pad=4,
                                     avoid_lines=[("h", -np.log10(C.Q_CUTOFF))]):
                a_.set_bbox(dict(facecolor="white", edgecolor="none", pad=0.4))
    S.finish(fig, list(zip(axes.ravel(), "abcdef")))
    return fig, out


def figure4(d):
    """Volcano plots after the reporting criteria (proteins measured in >= 3 of 5 runs of both
    compared conditions and not biological exclusions); a-c three-condition proDA (primary),
    d-f pairwise proDA (sensitivity analysis). Coloured: significant."""
    return _volcano(d, filtered=True)


def supplementary_figure1(d):
    """As Figure 4, for all proteins: open circles, significant but measured in fewer than 3 of
    5 runs of a condition; open diamonds, significant biological exclusions."""
    return _volcano(d, filtered=False)


# ------------------------------------------------------------------ Figure 5
SHORT_DESCRIPTION = {
    "Uncharacterized protein": "Uncharacterised protein",
    "Steroid dehydrogenase, putative": "Steroid dehydrogenase, putative",
    "Zinc finger protein, putative": "Zinc finger protein, putative",
}


def _short_description(text):
    t = _first(text)
    return SHORT_DESCRIPTION.get(t, t)


def zscores(d, protein_ids):
    """Normalised log2 intensity standardised per protein with the mean and SD (n - 1) of its
    measured runs only; missing measurements stay missing."""
    v = d.norm[C.NORMALISATION].loc[list(protein_ids), d.samples]
    return v.sub(v.mean(axis=1), axis=0).div(v.std(axis=1, ddof=1), axis=0)


PATTERNS = ("lower in A than in WT", "higher in A than in WT", "differs between A and B, or B and WT only")


def pattern_order(d, f):
    """Finding proteins grouped by pattern: a finding in A vs WT and lower in A; a finding in
    A vs WT and higher in A; the rest. Within a group, as in findings() (first comparison, then
    absolute log2 fold change). Returns the protein IDs and their group numbers."""
    ids = list(dict.fromkeys(f.protein_id))
    awt = f[f.comparison == "A vs WT"].set_index("protein_id").log2fc
    group = {p: 0 if p in awt.index and awt[p] < 0 else 1 if p in awt.index else 2 for p in ids}
    ids = sorted(ids, key=lambda p: (group[p], ids.index(p)))
    return ids, np.array([group[p] for p in ids])


def reporting_marks(d, ids):
    """Per protein and comparison: "*" a finding (significant and meets every reporting
    criterion), "\u2020" significant but fails the measurement-coverage criterion, "" otherwise."""
    res = d.results.set_index(["protein_id", "comparison"])
    marks = {}
    for pid in ids:
        for cn in C.CONTRASTS:
            r = res.loc[(pid, C.LABEL[cn])]
            retained = bool(r.significant and r.well_quantified and r.biological_exclusion == "")
            marks[(pid, cn)] = "*" if retained else "\u2020" if r.significant and not r.well_quantified else ""
    return marks


def figure5(d):
    """The proteins retained as a finding in at least one comparison (rows aligned in both panels,
    grouped by pattern: pattern_order). a row-standardised normalised log2 intensity in all 15 runs;
    missing measurements light grey, hatched. b log2 fold change of three-condition proDA in all
    three comparisons, written in each tile; * finding, \u2020 significant but insufficient coverage.
    Separate palettes (style.ZSCORE_MAP, style.FOLD_CHANGE_MAP), a colour bar per panel."""
    samples, cond = d.samples, d.condition_of
    f = findings(d)
    res = d.results.set_index(["protein_id", "comparison"])
    ids, groups = pattern_order(d, f)
    z = zscores(d, ids)
    zmax = float(np.ceil(np.nanmax(np.abs(z.to_numpy())) * 2) / 2)
    fc = pd.DataFrame({cn: [res.loc[(p, C.LABEL[cn])].log2fc for p in ids] for cn in C.CONTRASTS}, index=ids)
    fcmax = float(np.ceil(np.abs(fc.to_numpy()).max()))
    marks = reporting_marks(d, ids)
    pos = S.run_axis(samples, cond, gap=0.4)
    rows = np.arange(len(ids), dtype=float)
    TILE = dict(edgecolor="white", lw=0.6)

    # fixed layout in mm: identifiers | a (15 runs) | b (3 comparisons) | description; keys below
    W, H = S.DOUBLE_COLUMN / S.MM, 56.5
    left, a_w, gap, b_w, top, bottom = 18.0, 58.0, 8.0, 36.0, 11.0, 15.0
    fig = plt.figure(figsize=(W * S.MM, H * S.MM))
    fig.set_layout_engine("none")
    hy = (H - top - bottom) / H
    ax = fig.add_axes([left / W, bottom / H, a_w / W, hy])
    axb = fig.add_axes([(left + a_w + gap) / W, bottom / H, b_w / W, hy])

    # a: measured abundance
    znorm = plt.Normalize(-zmax, zmax)
    for ri, pid in zip(rows, ids):
        for x, s in zip(pos, samples):
            v = z.loc[pid, s]
            if np.isnan(v):
                ax.add_patch(Rectangle((x - 0.5, ri), 1, 1, facecolor=S.MISSING_GREY, lw=0))
                ax.add_patch(Rectangle((x - 0.5, ri), 1, 1, fill=False, hatch="/////", edgecolor="#B4B4B4", lw=0))
                ax.add_patch(Rectangle((x - 0.5, ri), 1, 1, fill=False, **TILE))
            else:
                ax.add_patch(Rectangle((x - 0.5, ri), 1, 1, facecolor=S.ZSCORE_MAP(znorm(v)), **TILE))
    x0, x1 = pos[0] - 0.5, pos[-1] + 0.5
    ax.set_xlim(x0, x1)
    for c in C.CONDITIONS:                    # condition key above the columns
        xs = pos[[samples.index(s) for s in d.runs(c)]]
        ax.add_patch(Rectangle((xs.min() - 0.5 + 0.04, -0.5), xs.max() - xs.min() + 1 - 0.08, 0.26,
                               color=S.CONDITION_COLOURS[c], lw=0, clip_on=False))
        ax.text(xs.mean(), -0.62, c, ha="center", va="bottom", fontsize=S.TICK_FONT, clip_on=False)
    ax.set_xticks(pos, [d.run_of[s] for s in samples], rotation=90, fontsize=S.SMALL_FONT)
    ax.set_xlabel("MS run", fontsize=S.TICK_FONT, labelpad=1)
    genes = [_first(res.loc[(p, "A vs WT")].gene_names) for p in ids]
    ax.set_yticks(rows + 0.5, genes, fontsize=S.SMALL_FONT)

    # b: model-estimated fold changes
    fnorm = plt.Normalize(-fcmax, fcmax)
    for ri, pid in zip(rows, ids):
        for k, cn in enumerate(C.CONTRASTS):
            v, m = fc.loc[pid, cn], marks[(pid, cn)]
            axb.add_patch(Rectangle((k, ri), 1, 1, facecolor=S.FOLD_CHANGE_MAP(fnorm(v)), **TILE))
            rgb = np.array(S.FOLD_CHANGE_MAP(fnorm(v))[:3])
            dark = rgb @ [0.2126, 0.7152, 0.0722] < 0.33      # white text on dark tiles (relative luminance)
            axb.text(k + 0.5, ri + 0.5, _minus(f"{v:+.2f}") + m, ha="center", va="center", fontsize=S.SMALL_FONT,
                     color="white" if dark else "#1A1A1A", fontweight="bold" if m == "*" else "normal")
    axb.set_xlim(0, 3)
    for k, cn in enumerate(C.CONTRASTS):       # comparison headers on the baseline of a's condition labels
        axb.text(k + 0.5, -0.62, C.LABEL[cn], ha="center", va="bottom", fontsize=S.TICK_FONT, clip_on=False)
    axb.set_xticks([]); axb.set_yticks([])
    for ri, pid in zip(rows, ids):
        axb.text(3 + 2.5 / b_w * 3, ri + 0.5, _short_description(res.loc[(pid, "A vs WT")].description),
                 ha="left", va="center", fontsize=S.SMALL_FONT, color=S.NOTE_GREY, clip_on=False)

    for a_ in (ax, axb):
        a_.set_ylim(rows[-1] + 1, 0)
        a_.tick_params(length=0, pad=1.5)
        for sp in a_.spines.values():
            sp.set_visible(False)
        for g in np.flatnonzero(np.diff(groups)) + 1:     # gaps between the pattern groups
            a_.axhline(g, color="white", lw=2.4, zorder=3)
    ax.set_title("Measured abundance", loc="left", fontsize=S.FONT, pad=14)
    axb.set_title("Estimated log$_2$ fold change", loc="left", fontsize=S.FONT, pad=14, x=0.09)   # clear of the letter

    # keys, on one baseline: a colour bar under each panel, the missing-value key and the marks
    KEY_Y = 3.4
    def bar(x_mm, w_mm, cmap, norm, ticks, labels, label):
        cax = fig.add_axes([x_mm / W, KEY_Y / H, w_mm / W, 1.2 / H])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
        cb.set_ticks(ticks, labels=labels)
        cb.outline.set_linewidth(0.3); cb.ax.tick_params(width=0.3, length=1.5, labelsize=S.SMALL_FONT, pad=1)
        fig.text(x_mm / W, (KEY_Y + 2.0) / H, label, fontsize=S.SMALL_FONT, va="bottom")
    bar(left, 26, S.ZSCORE_MAP, znorm, [-zmax, 0, zmax], [_minus(f"{-zmax:g}"), "0", f"+{zmax:g}"],
        "Row z-score of log$_2$ intensity")
    fig.legend(handles=[Patch(facecolor=S.MISSING_GREY, edgecolor="#B4B4B4", hatch="/////", lw=0,
                              label="Not measured (not zero)")],
               loc="center left", fontsize=S.SMALL_FONT, frameon=False,
               bbox_to_anchor=((left + 31) / W, (KEY_Y + 0.6) / H), handlelength=1.4, handleheight=0.9,
               borderaxespad=0, handletextpad=0.5)
    bx = left + a_w + gap
    bar(bx, b_w, S.FOLD_CHANGE_MAP, fnorm, [-fcmax, 0, fcmax], [_minus(f"{-fcmax:g}"), "0", f"+{fcmax:g}"],
        "Estimated log$_2$ fold change (first / second condition)")
    # marks key: one line directly under the tiles of b
    fig.text(bx / W, (bottom - 2.2) / H, "* Meets all reporting criteria     \u2020 Significant, insufficient measurement coverage", fontsize=S.SMALL_FONT,
             va="top", ha="left")
    S.finish(fig, [(ax, "a"), (axb, "b")])

    out = {"proteins": genes, "zmax": zmax, "fcmax": fcmax, "missing": int(z.isna().sum().sum()),
           "n_findings": len(f),
           "marks": {(g, cn): marks[(p, cn)] for g, p in zip(genes, ids) for cn in C.CONTRASTS},
           "mean_z": {c: z[d.runs(c)].mean(axis=1).round(2).tolist() for c in C.CONDITIONS}}
    return fig, out


# ------------------------------------------------------------------ Figure 6
def figure6(d):
    """The two A vs B acyl-CoA synthetase candidates in rows (PF3D7_0401900, PF3D7_1479000) and
    two measurement types in columns: normalised log2 intensity of each measured run (short line:
    mean of the measured runs; runs without a value are not drawn) and peptides quantified in
    each run (0 drawn as an open circle). Runs in run order within WT, A and B. Shared scales per
    column; the A vs B statistics of the primary analysis in each intensity panel."""
    ids = list(ACS_FIGURE)
    samples = d.samples
    vals = d.norm[C.NORMALISATION].loc[ids, samples]
    pep = d.peptides_per_run.loc[ids, samples]
    res = d.results.set_index(["protein_id", "comparison"])
    lo, hi = np.floor(np.nanmin(vals.to_numpy()) - 0.5), np.ceil(np.nanmax(vals.to_numpy()) + 1.6)
    pep_top = int(np.ceil((pep.to_numpy().max() + 1) / 5) * 5)
    slot = np.linspace(-0.26, 0.26, 5)               # run order within a condition
    fig, axs = plt.subplots(2, 2, figsize=(112 * S.MM, 80 * S.MM), sharex=True,
                            gridspec_kw={"width_ratios": [1.15, 1]})
    fig.get_layout_engine().set(rect=(0, 0, 1, 0.975), w_pad=0.03, h_pad=0.03, wspace=0.06, hspace=0.06)
    out = {}
    for i, pid in enumerate(ids):
        ax, axp = axs[i, 0], axs[i, 1]
        v, p = vals.loc[pid], pep.loc[pid]
        for k, c in enumerate(C.CONDITIONS):
            rs = d.runs(c)
            x = k + slot
            y = v[rs].to_numpy()
            m = ~np.isnan(y)
            col = S.CONDITION_COLOURS[c]
            ax.scatter(x[m], y[m], s=S.POINT, color=col, edgecolor="white", lw=0.3, zorder=3)
            ax.plot([k - 0.34, k + 0.34], [np.nanmean(y)] * 2, color="#000000", lw=0.8, zorder=2,
                    solid_capstyle="butt")
            ax.text(k, lo + 0.1, f"{int(m.sum())}/5", ha="center", va="bottom", fontsize=S.SMALL_FONT,
                    color=S.NOTE_GREY)
            pc = p[rs].to_numpy()
            zero = pc == 0
            axp.scatter(x[~zero], pc[~zero], s=S.POINT, color=col, edgecolor="white", lw=0.3, zorder=3)
            axp.scatter(x[zero], pc[zero], s=S.POINT * 0.8, facecolor="white", edgecolor=col, lw=0.8, zorder=3,
                        clip_on=False)
        r = res.loc[(pid, "A vs B")]
        ax.text(0.03, 0.98, ACS[pid], transform=ax.transAxes, ha="left", va="top", fontsize=S.FONT,
                fontweight="bold")
        ax.text(0.03, 0.865, _minus(f"A vs B: log$_2$FC {r.log2fc:+.2f}, q = {R._q(r.qvalue)}")
                + ("" if r.significant else " (n.s.)"), transform=ax.transAxes, ha="left", va="top",
                fontsize=S.SMALL_FONT, color=S.NOTE_GREY)
        ax.set_ylim(lo, hi); ax.yaxis.set_major_locator(plt.MultipleLocator(2))
        axp.set_ylim(-0.8, pep_top); axp.yaxis.set_major_locator(plt.MultipleLocator(5))
        out[ACS[pid]] = {"A_vs_B": (float(r.log2fc), float(r.qvalue), bool(r.significant)),
                         "runs": {c: int(v[d.runs(c)].notna().sum()) for c in C.CONDITIONS},
                         "peptides": {c: p[d.runs(c)].tolist() for c in C.CONDITIONS}}
    for ax in axs.ravel():
        ax.set_xlim(-0.55, 2.55)
        ax.set_xticks(range(3), C.CONDITIONS)
        ax.tick_params(axis="x", length=0)
    axs[0, 0].set_title("Normalised log$_2$ intensity", loc="left", fontsize=S.FONT)    # column headers
    axs[0, 1].set_title("Peptides quantified", loc="left", fontsize=S.FONT)
    S.legend_below(fig, S.condition_handles()
                   + [plt.Line2D([], [], color="#000000", lw=0.8, label="Mean of measured runs"),
                      plt.Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec="#595959", mew=0.8,
                                 label="0 peptides")])
    S.finish(fig, list(zip(axs.ravel(), "abcd")))
    return fig, out


FIGURES = {"Figure1": figure1, "Figure2": figure2, "Figure3": figure3, "Figure4": figure4,
           "Figure5": figure5, "Figure6": figure6}
SUPPLEMENTARY = {"Supplementary_Figure1": supplementary_figure1}
