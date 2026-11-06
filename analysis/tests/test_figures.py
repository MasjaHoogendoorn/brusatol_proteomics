"""The figure system: palette contract, plotting categories, output properties."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pfx
import pfxfig as F

MAIN = ["M1_missingness", "M2_preprocessing", "M3_pca", "M4_volcano",
        "M5_method_comparison", "M6_examples"]
SUPP = ["S1_correlation", "S2_detection", "S3_normalisation",
        "S4_significance_vs_evidence", "S5_filtered_volcano_grid",
        "S6_refit_volcano_grid"]
FILT = ["F1_normalisation", "F2_missingness", "F3_differential"]
# stage 8: one per contrast, named for what they compare
CMP = [f"biozentrum_normalization_proda_comparison_{c}"
       for c in ("A_vs_WT", "B_vs_WT", "A_vs_B")]
# stage 9: one detection heatmap per contrast
DET = [f"detection_heatmap_{c}" for c in ("A_vs_WT", "B_vs_WT", "A_vs_B")]
# stage 10: the conclusion figure, one per contrast
CONC = [f"filtered_biozentrum_vs_proda_{c}"
        for c in ("A_vs_WT", "B_vs_WT", "A_vs_B")]
# stage 11: the presentation slides, one per contrast
PRES = [f"overlap_five_approaches_{c}" for c in ("A_vs_WT", "B_vs_WT", "A_vs_B")]
TBT = ["T1_normalisation_reference", "T2_foldchange_agreement",
       "T3_significance_composition"]
SUBDIR = {**{s: "main" for s in MAIN},
          **{s: "supplementary" for s in SUPP},
          **{s: "filtering" for s in FILT},
          **{s: "two_by_two" for s in TBT}}


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config()


@pytest.fixture(scope="session")
def adata(cfg):
    return pfx.load_h5ad(cfg)


@pytest.fixture(scope="session")
def figdir(cfg):
    d = cfg["output_dir"] / "figures"
    if not (d / "main").exists():
        pytest.skip("figures not built yet; run 04_figures.py")
    return d


# --------------------------------------------------------------------------- #
# the colour contract
# --------------------------------------------------------------------------- #
def test_palette_contract_holds(cfg):
    """One call covering every rule; 04_figures.py refuses to run if it fails."""
    assert F.check_palette(cfg) == []


def test_every_data_colour_is_okabe_ito(cfg):
    f = cfg["figures"]
    used = set(f["condition_colors"].values()) | set(f["coverage_colors"].values())
    # NEUTRAL_INK is Okabe-Ito's "black" printed as charcoal; the module
    # docstring and check_palette both allow it, and WT uses it.
    assert {c.upper() for c in used} <= (F.OKABE_ITO | F.NEUTRAL_INK)


def test_conditions_keep_their_meaning(cfg):
    """WT charcoal, A blue, B orange - fixed across the whole project.

    WT is Okabe-Ito's first entry rendered as charcoal #2B2B2B rather than pure
    black: one value, used everywhere, so no figure can drift back to #000000.
    """
    assert cfg["figures"]["condition_colors"] == {
        "WT": "#2B2B2B", "A": "#0072B2", "B": "#E69F00"}


def test_coverage_does_not_reuse_a_condition_hue(cfg):
    cond = {v.upper() for v in cfg["figures"]["condition_colors"].values()} - {"#000000"}
    cov = {v.upper() for v in cfg["figures"]["coverage_colors"].values()}
    assert not (cov & cond)


def test_annotation_red_is_never_a_data_colour(cfg):
    f = cfg["figures"]
    data = {v.lower() for v in f["condition_colors"].values()} | \
           {v.lower() for v in f["coverage_colors"].values()} | {f["neutral"].lower()}
    assert f["annotation_red"].lower() not in data


def test_the_flagged_coverage_class_is_not_the_faintest(cfg):
    f = cfg["figures"]
    assert f["coverage_filled"]["one_zero"] and not f["coverage_filled"]["weaker_12"]
    assert F.contrast(f["coverage_colors"]["one_zero"], "#ffffff") >= 3.0


# --------------------------------------------------------------------------- #
# plotting categories
# --------------------------------------------------------------------------- #
def test_coverage_class_boundaries():
    assert list(F.coverage_class(np.arange(6))) == [
        "one_zero", "weaker_12", "weaker_12", "both_ge3", "both_ge3", "both_ge3"]


def test_coverage_class_uses_the_per_condition_minimum(cfg, adata):
    """Not the workbook's Observed_<contrast>, which is the maximum."""
    obs = pfx.observed_counts(adata, cfg["conditions"])
    summary = pfx.load_summary_sheet(cfg, adata)
    ev = pfx.evidence_tiers(adata, cfg)
    for cn in cfg["contrasts"]:
        a_, b_ = cn.split("_vs_")
        lo = np.minimum(obs[a_].to_numpy(), obs[b_].to_numpy())
        hi = np.maximum(obs[a_].to_numpy(), obs[b_].to_numpy())
        used = ev[ev.contrast == cn].set_index("feature").loc[
            adata.var_names.astype(str), "min_observed"].to_numpy()
        assert (used == lo).all()
        wb = pd.to_numeric(summary[f"Observed_{cn}"], errors="coerce").to_numpy()
        assert (wb == hi).all()
        k = F.coverage_class(lo)
        assert pd.isna(k).sum() == 0 and set(k) <= set(F.COV_ORDER)


def test_volcano_clips_nothing(cfg, adata):
    ev = pfx.evidence_tiers(adata, cfg)
    y = -np.log10(np.clip(ev.qvalue.to_numpy(), 1e-300, None))
    xlim = np.ceil(np.nanmax(np.abs(ev.log2fc.to_numpy())) * 2) / 2
    ylim = np.ceil(np.nanmax(y)) + 0.5
    assert (np.abs(ev.log2fc.to_numpy()) <= xlim).all()
    assert (y <= ylim).all()


def test_correlation_panel_uses_one_fixed_universe_with_nothing_imputed(adata):
    fixed = pfx.complete_case_mask(adata)
    sub = np.asarray(adata.layers["normalized"], dtype=float)[:, fixed]
    assert not np.isnan(sub).any()
    assert pfx.imputation_mask(adata)[:, fixed].sum() == 0


def test_missingness_panel_equals_the_imputed_fraction(adata):
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert np.allclose(100 * np.isnan(raw).mean(axis=1),
                       100 * pfx.imputation_mask(adata).mean(axis=1))


# --------------------------------------------------------------------------- #
# output properties
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("stem", MAIN + SUPP + FILT + TBT)
def test_each_figure_exists_in_every_format_at_double_column_width(figdir, cfg, stem):
    sub = SUBDIR[stem]
    if not (figdir / sub).exists():
        pytest.skip(f"{sub} figures not built")
    for ext in cfg["figures"]["formats"]:
        f = figdir / sub / f"{stem}.{ext}"
        assert f.exists() and f.stat().st_size > 0, f"missing {f.name}"
    svg = (figdir / sub / f"{stem}.svg").read_text()[:800]
    w = float(re.search(r'width="([\d.]+)pt"', svg).group(1)) / 72 * 25.4
    assert abs(w - cfg["figures"]["width_mm"]) < 1.0, f"{stem}: {w:.1f} mm"


def test_svg_text_stays_editable(figdir):
    assert "<text" in (figdir / "main" / "M4_volcano.svg").read_text()


def test_every_figure_has_a_caption(figdir):
    caps = (figdir / "FIGURES.md").read_text()
    for stem in MAIN + SUPP + FILT + TBT:
        assert stem in caps, f"no caption for {stem}"


def test_no_figure_outside_the_declared_sets(figdir):
    """Keeps the collection from creeping back up."""
    found = {p.stem for p in figdir.rglob("*.pdf")}
    declared = set(MAIN + SUPP + FILT + TBT + CMP + DET + CONC + PRES)
    assert found <= declared, f"unexpected figures: {sorted(found - declared)}"
    assert set(MAIN + SUPP) <= found, f"missing figures: {sorted(set(MAIN+SUPP) - found)}"


# --------------------------------------------------------------------------- #
# the declarative headlines must be true of the data they are drawn from
# --------------------------------------------------------------------------- #
def _filt(cfg, name, **kw):
    p = cfg["output_dir"] / "filtering" / name
    if not p.exists():
        pytest.skip(f"{name} not built")
    return pd.read_csv(p, **kw)


def test_f1_headline_coverage_moves_the_reference_and_biology_does_not(cfg):
    """'Coverage filtering moves the normalisation reference by condition;
    biological exclusions leave it unchanged.'"""
    o = _filt(cfg, "normalisation_offsets.csv", dtype={"sample": str})
    assert o.delta_biology.abs().max() < 0.05, "biology moves offsets after all"
    assert o.delta_coverage.abs().max() > 0.3, "coverage barely moves offsets"
    by = o.groupby("condition").delta_coverage.median()
    assert by.max() > 0 > by.min(), "coverage shift is not condition-specific"


def test_f2_headline_detection_rises_with_abundance_and_a_is_lowest(cfg):
    """'Detection probability rises with abundance, and condition A detects
    least at matched abundance.'"""
    m = _filt(cfg, "missingness_vs_abundance.csv.gz", dtype={"protein_id": str})
    rates = {}
    for c in cfg["conditions"]:
        ref = m[f"reference_log2_excl_{c}"].to_numpy(float)
        obs = m[f"observed_{c}"].to_numpy(float)
        ok = np.isfinite(ref)
        ref, obs = ref[ok], obs[ok]
        e = np.quantile(ref, np.linspace(0, 1, 11))
        idx = np.clip(np.digitize(ref, e[1:-1]), 0, 9)
        r = np.array([obs[idx == b].mean() / 5 for b in range(10)])
        assert r[0] < r[-1], f"{c}: detection does not rise with abundance"
        rates[c] = r
    others = [c for c in cfg["conditions"] if c != "A"]
    low = slice(0, 5)   # where the curves are separable at all
    for c in others:
        assert (rates["A"][low] < rates[c][low]).all(), \
            f"A is not below {c} in the lower deciles"


def test_f3_headline_the_refit_not_the_filter_removes_almost_all_the_hits(cfg):
    """'Filtering the published results removes a minority of the hits;
    refitting after filtering removes almost all of them.'

    Re-derived from the tables the figure is drawn from, in the CURRENT
    descriptive definition: ProteoFlux's own q-values, never re-corrected.
    """
    d = cfg["output_dir"] / "filtering" / "contrast"
    if not (d / "analysis_a_by_strategy.csv").exists():
        pytest.skip("contrast tables not built")
    a = pd.read_csv(d / "analysis_a_by_strategy.csv")
    if not (d / "analysis_b_by_strategy.csv").exists():
        pytest.skip("refit tables not built")
    b = pd.read_csv(d / "analysis_b_by_strategy.csv")
    for cn in cfg["contrasts"]:
        published = int(a[(a.contrast == cn)
                          & (a.strategy == "original")].significant_original_q.iloc[0])
        filtered = int(a[(a.contrast == cn)
                         & (a.strategy == "coverage")].significant_original_q.iloc[0])
        refit = int(b[(b.contrast == cn)
                      & (b.strategy == "coverage")].significant_refit.iloc[0])
        assert filtered > 0.1 * published, (
            f"{cn}: descriptive filtering leaves {filtered}/{published}, which is not "
            "'a minority removed'")
        assert refit < 0.1 * published, (
            f"{cn}: the refit leaves {refit}/{published}, which is not 'almost all "
            "removed'")
        assert refit < filtered, f"{cn}: the refit is not the stricter step"


def test_the_descriptive_filtering_does_not_recompute_any_statistic(cfg):
    """Decision: S5/F3 keep ProteoFlux's log2FC, p and q unchanged.

    The published row must be the published result exactly, and every retained
    protein's q must be its original q, filter or no filter.
    """
    d = cfg["output_dir"] / "filtering" / "contrast"
    if not (d / "analysis_a_per_protein.csv.gz").exists():
        pytest.skip("contrast tables not built")
    long = pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str})
    base = long[long.strategy == "original"].set_index(["protein_id", "contrast"])
    for s in ["coverage", "biology", "combined"]:
        t = long[long.strategy == s].set_index(["protein_id", "contrast"])
        j = t.index
        assert np.allclose(t.log2fc, base.loc[j].log2fc, equal_nan=True), f"{s}: log2FC moved"
        assert np.allclose(t.pvalue, base.loc[j].pvalue, equal_nan=True), f"{s}: p moved"
        assert np.allclose(t.q_original, base.loc[j].q_original, equal_nan=True), \
            f"{s}: q_original moved"
    a = pd.read_csv(d / "analysis_a_by_strategy.csv")
    thr = float(cfg["qvalue_threshold"])
    for cn in cfg["contrasts"]:
        for s in ["original", "coverage", "biology", "combined"]:
            t = long[(long.contrast == cn) & (long.strategy == s) & long.retained]
            row = a[(a.contrast == cn) & (a.strategy == s)].iloc[0]
            assert int((t.q_original < thr).sum()) == int(row.significant_original_q), \
                f"{cn}/{s}: significant_original_q does not match the per-protein table"


# --------------------------------------------------------------------------- #
# the interactive companion must agree with the static S5 and with the tables
# --------------------------------------------------------------------------- #
STRATEGY_ORDER = ["original", "coverage", "biology", "combined"]


@pytest.fixture(scope="session")
def interactive(cfg):
    pytest.importorskip("plotly")
    d = cfg["output_dir"] / "filtering" / "contrast"
    if not (d / "analysis_a_per_protein.csv.gz").exists():
        pytest.skip("contrast tables not built")
    return F.s5_interactive_figure(
        cfg,
        pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str}),
        pd.read_csv(d / "integrated_results.csv.gz", dtype={"protein_id": str}),
        pfx, q_col="q_original", published_only=True, title_key="s5_companion")


def _panel_traces(fig, r, c, ncol=4):
    axis = "x" + ("" if (r == 0 and c == 0) else str(r * ncol + c + 1))
    return [t for t in fig.data if t.xaxis == axis]


def test_interactive_panels_hold_exactly_the_tested_proteins(cfg, interactive):
    d = cfg["output_dir"] / "filtering" / "contrast"
    tab = pd.read_csv(d / "analysis_a_by_strategy.csv")
    long = pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str})
    thr, fcthr = float(cfg["qvalue_threshold"]), float(cfg["log2fc_threshold"])
    for r, cn in enumerate(cfg["contrasts"]):
        for c, s in enumerate(STRATEGY_ORDER):
            tr = _panel_traces(interactive, r, c)
            row = tab[(tab.contrast == cn) & (tab.strategy == s)].iloc[0]
            assert sum(len(t.x) for t in tr) == int(row.testing_universe), f"{cn}/{s}"
            sig = sum(len(t.x) for t in tr if not t.name.startswith("not"))
            # the published q-value, not the exploratory recomputed one
            t = long[(long.contrast == cn) & (long.strategy == s) & long.retained]
            want = int(((t.q_original < thr) & (t.log2fc.abs() >= fcthr)).sum())
            assert sig == want, f"{cn}/{s}: {sig} drawn significant, published q gives {want}"


def test_interactive_uses_the_same_colour_rule_as_the_static_figure(cfg, interactive):
    cc = cfg["figures"]["condition_colors"]
    for r, cn in enumerate(cfg["contrasts"]):
        up, down = pfx.contrast_conditions(cn)
        for c in range(len(STRATEGY_ORDER)):
            for t in _panel_traces(interactive, r, c):
                if t.name.startswith("not"):
                    continue
                cond = t.name.replace("higher in ", "")
                assert t.marker.color == cc[cond]
                x = np.asarray(t.x, dtype=float)
                assert (x > 0).all() if cond == up else (x < 0).all()


def test_interactive_shares_axis_limits_within_each_row(cfg, interactive):
    for r in range(len(cfg["contrasts"])):
        xr, yr = set(), set()
        for c in range(len(STRATEGY_ORDER)):
            k = "" if (r == 0 and c == 0) else str(r * 4 + c + 1)
            xr.add(tuple(interactive.layout[f"xaxis{k}"].range))
            yr.add(tuple(interactive.layout[f"yaxis{k}"].range))
        assert len(xr) == 1 and len(yr) == 1, f"row {r} axes differ between panels"


def test_interactive_hover_metadata_matches_the_master_table(cfg, interactive):
    m = pd.read_csv(cfg["output_dir"] / "filtering" / "contrast"
                    / "integrated_results.csv.gz",
                    dtype={"protein_id": str}).set_index("protein_id")
    seen = set()
    for t in interactive.data:
        if t.customdata is None:
            continue
        cd = np.asarray(t.customdata)
        for k in range(0, len(cd), 37):          # every 37th point, ~1000 checks
            pid = cd[k][0]
            seen.add(pid)
            assert str(cd[k][1]) == str(m.loc[pid, "gene_names"])
            for j, c in zip((3, 4, 5), cfg["conditions"] and ["WT", "A", "B"]):
                assert int(cd[k][j]) == int(m.loc[pid, f"observed_{c}"])
            flagged = str(cd[k][8]) == "biologically excluded"
            assert flagged == bool(m.loc[pid, "biologically_excluded"])
    assert len(seen) > 500, "hover spot-check covered too few proteins"


def test_interactive_is_written_beside_the_static_figure(cfg):
    pytest.importorskip("plotly")
    p = cfg["output_dir"] / "figures" / "interactive" / "S5_filtered_volcano_grid.html"
    if not p.exists():
        pytest.skip("interactive companion not built")
    head = p.read_text(errors="ignore")[:400000]
    assert "plotly" in head.lower(), "plotly.js is not embedded; the file needs a network"


# --------------------------------------------------------------------------- #
# the ProteoFlux-values-only volcano grid
# --------------------------------------------------------------------------- #
def test_biozentrum_volcano_uses_only_the_delivered_statistics(cfg):
    """Coordinates, significance and hover must all be ProteoFlux's own, with
    no re-corrected q-value anywhere in the file."""
    pytest.importorskip("plotly")
    p = (cfg["output_dir"] / "figures" / "interactive"
         / "proteoflux_biozentrum_volcano_filter_comparison.html")
    if not p.exists():
        pytest.skip("not built")
    h = p.read_text()
    assert "as published" not in h, "the second q-value is back"
    assert "customdata[7]" not in h, "the recomputed q is still wired into the hover"
    assert h.count("Plotly.newPlot") == 1
    d = cfg["output_dir"] / "filtering" / "contrast"
    long = pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str})
    fig = F.s5_interactive_figure(
        cfg, long,
        pd.read_csv(d / "integrated_results.csv.gz", dtype={"protein_id": str}),
        pfx, q_col="q_original", published_only=True)
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg["log2fc_threshold"])
    for r, cn in enumerate(cfg["contrasts"]):
        for c, s in enumerate(["original", "coverage", "biology", "combined"]):
            axis = "x" + ("" if (r == 0 and c == 0) else str(r * 4 + c + 1))
            tr = [t for t in fig.data if t.xaxis == axis]
            t = long[(long.contrast == cn) & (long.strategy == s) & long.retained]
            assert sum(len(x.x) for x in tr) == len(t), f"{cn}/{s}: wrong population"
            sig = sum(len(x.x) for x in tr if not x.name.startswith("not"))
            want = int(((t.q_original < thr) & (t.log2fc.abs() >= fcthr)).sum())
            assert sig == want, f"{cn}/{s}: {sig} significant, published q gives {want}"


def test_biozentrum_workbook_matches_the_figure_point_for_point(cfg):
    """The workbook must be the figure's contents, not a near-miss of them."""
    pytest.importorskip("plotly")
    xl = (cfg["output_dir"] / "figures" / "interactive"
          / "proteoflux_biozentrum_volcano_filter_comparison.xlsx")
    if not xl.exists():
        pytest.skip("workbook not built")
    d = cfg["output_dir"] / "filtering" / "contrast"
    long = pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str})
    fig = F.s5_interactive_figure(
        cfg, long,
        pd.read_csv(d / "integrated_results.csv.gz", dtype={"protein_id": str}),
        pfx, q_col="q_original", published_only=True)
    summary = pd.read_excel(xl, sheet_name="Summary")
    for r, cn in enumerate(cfg["contrasts"]):
        name = cn.replace("_vs_", " vs ")
        sheet = pd.read_excel(xl, sheet_name=name)
        assert len(sheet) == 3582, f"{name}: one row per protein expected"
        assert not sheet.protein.duplicated().any(), f"{name}: duplicated proteins"
        # a blank cell in a spreadsheet reads as missing data; none of this is
        assert int(sheet.isna().sum().sum()) == 0, f"{name}: blank cells"
        for c in [c for c in sheet.columns if c.startswith("in panel:")] + \
                 ["significant", "on PI exclusion list"]:
            assert set(sheet[c].unique()) <= {"yes", "no"}, f"{name}/{c}"
        for c, s in enumerate(["original", "coverage", "biology", "combined"]):
            axis = "x" + ("" if (r == 0 and c == 0) else str(r * 4 + c + 1))
            tr = [t for t in fig.data if t.xaxis == axis]
            lab = F.CONTRAST_LABEL[s].replace("$\\geq$", ">=")
            shown = sheet[f"in panel: {lab}"] == "yes"
            sig = (sheet.significant == "yes") & shown
            assert int(shown.sum()) == sum(len(t.x) for t in tr), f"{name}/{s}: drawn"
            assert int(sig.sum()) == sum(
                len(t.x) for t in tr if not t.name.startswith("not")), f"{name}/{s}: sig"
            row = summary[(summary.contrast == name) & (summary.panel == lab)].iloc[0]
            assert int(row["proteins drawn"]) == int(shown.sum())
            assert int(row["significant"]) == int(sig.sum())


# --------------------------------------------------------------------------- #
# every interactive page must render without WebGL
# --------------------------------------------------------------------------- #
def test_no_interactive_page_requires_webgl():
    """Scattergl needs WebGL; a browser without it renders the WHOLE page as
    "WebGL is not supported by your browser" instead of the figure. Every page
    here is meant to be opened by whoever it is sent to, so none may use it."""
    src = (Path(__file__).resolve().parents[1] / "pfxfig.py").read_text()
    assert "go.Scattergl(" not in src, "a figure was built with Scattergl again"


def test_built_figures_contain_no_webgl_traces(cfg):
    """Checked on the figure objects, not the HTML.

    Grepping the page for "scattergl" is useless: plotly.js declares a default
    for every trace type in the embedded `simple_white` template, so the word
    is in every file whatever the traces are. Only trace.type is the answer.
    """
    pytest.importorskip("plotly")
    d = cfg["output_dir"] / "filtering" / "contrast"
    if not (d / "analysis_a_per_protein.csv.gz").exists():
        pytest.skip("contrast tables not built")
    long = pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str})
    master = pd.read_csv(d / "integrated_results.csv.gz", dtype={"protein_id": str})
    figs = [F.s5_interactive_figure(cfg, long, master, pfx, q_col="q_original",
                                    published_only=True)]
    tbt = cfg["output_dir"] / "two_by_two" / "integrated_per_protein.csv.gz"
    if tbt.exists():
        lg = pd.read_csv(tbt, dtype={"protein_id": str})
        for cn in cfg["contrasts"]:
            figs.append(F.method_comparison_interactive(
                cfg, Path("/tmp"), lg, cn, pfx)[0])
    for fig in figs:
        bad = sorted({t.type for t in fig.data if t.type and "gl" in t.type})
        assert not bad, f"WebGL trace types in a built figure: {bad}"


def test_built_pages_are_self_contained(cfg):
    """No network at view time: plotly.js inlined, no external script tags."""
    figdir = cfg["output_dir"] / "figures"
    pages = [p for p in sorted(figdir.rglob("*.html"))
             if not p.name.endswith(".handsaved-backup.html")]
    if not pages:
        pytest.skip("no interactive pages built")
    for p in pages:
        h = p.read_text(errors="ignore")
        assert "plotly" in h.lower(), f"{p.name}: plotly.js is not embedded"
        assert not re.search(r'<script[^>]+src=["\']https?://', h), \
            f"{p.name} loads a script over the network"


def test_no_interactive_title_leaks_matplotlib_mathtext(cfg):
    """Plotly has no mathtext: "$\\geq$3/5" would print literally."""
    pytest.importorskip("plotly")
    d = cfg["output_dir"] / "filtering" / "contrast"
    if not (d / "analysis_a_per_protein.csv.gz").exists():
        pytest.skip("contrast tables not built")
    fig = F.s5_interactive_figure(
        cfg, pd.read_csv(d / "analysis_a_per_protein.csv.gz", dtype={"protein_id": str}),
        pd.read_csv(d / "integrated_results.csv.gz", dtype={"protein_id": str}),
        pfx, q_col="q_original", published_only=True)
    texts = [a.text for a in fig.layout.annotations if a.text]
    texts += [ax.title.text for ax in
              (fig.layout[k] for k in fig.layout if k.startswith(("xaxis", "yaxis")))
              if ax.title.text]
    bad = [t for t in texts if "$" in t]
    assert not bad, f"mathtext in a plotly label: {bad}"
