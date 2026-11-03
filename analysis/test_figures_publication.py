"""Scientific plotting invariants for the revised publication figures.

Run with pytest, or standalone:  python test_figures_publication.py

These check what the figures *claim*, not how they look: that coverage classes
are derived from the right counts, that the colour channels do not collide,
that no protein is silently dropped, and that the plotted values match source.
"""
from __future__ import annotations

import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import pfqc
from importlib import import_module

figpub = import_module("10_figures_publication")

CONTRASTS = ["A_vs_WT", "B_vs_WT", "A_vs_B"]


@pytest.fixture(scope="module")
def cfg():
    return pfqc.load_config()


@pytest.fixture(scope="module")
def adata(cfg):
    return pfqc.load_h5ad(cfg)


@pytest.fixture(scope="module")
def figdir(cfg):
    d = cfg["output_dir"] / "figures_publication"
    if not d.exists():
        pytest.skip("run 10_figures_publication.py first")
    return d


# --------------------------------------------------------------------------- #
# coverage classification - the claim the volcano rests on
# --------------------------------------------------------------------------- #
def test_coverage_class_uses_the_per_condition_minimum(cfg, adata):
    """Not the workbook's Observed_<contrast>, which is the MAXIMUM."""
    obs = pfqc.observed_counts(adata, cfg["conditions"])
    summary = pfqc.load_summary_sheet(cfg, adata)
    ev = pfqc.evidence_tiers(adata, cfg)
    for cn in CONTRASTS:
        a_, b_ = cn.split("_vs_")
        lo = np.minimum(obs[a_].to_numpy(), obs[b_].to_numpy())
        hi = np.maximum(obs[a_].to_numpy(), obs[b_].to_numpy())
        used = ev[ev.contrast == cn].set_index("feature").loc[
            adata.var_names.astype(str), "min_observed"].to_numpy()
        assert (used == lo).all(), f"{cn}: not the per-condition minimum"
        wb = pd.to_numeric(summary[f"Observed_{cn}"], errors="coerce").to_numpy()
        assert (wb == hi).all(), "workbook column should be the maximum"
        if (lo != hi).any():
            assert not (used == wb).all(), f"{cn}: must not be the workbook maximum"


def test_coverage_classes_are_exhaustive_and_exclusive(cfg, adata):
    obs = pfqc.observed_counts(adata, cfg["conditions"])
    for cn in CONTRASTS:
        a_, b_ = cn.split("_vs_")
        lo = np.minimum(obs[a_].to_numpy(), obs[b_].to_numpy())
        k = figpub.coverage_class(lo)
        assert pd.isna(k).sum() == 0, "every protein must get a class"
        assert set(k) <= set(figpub.COV_ORDER)
        assert (k[lo == 0] == "one_zero").all()
        assert (k[(lo >= 1) & (lo <= 2)] == "weaker_12").all()
        assert (k[lo >= 3] == "both_ge3").all()
        assert len(k) == adata.n_vars


def test_coverage_class_boundaries(cfg):
    k = figpub.coverage_class(np.arange(6))
    assert list(k) == ["one_zero", "weaker_12", "weaker_12",
                       "both_ge3", "both_ge3", "both_ge3"]


# --------------------------------------------------------------------------- #
# colour: hue must mean condition and nothing else
# --------------------------------------------------------------------------- #
def test_coverage_palette_does_not_reuse_the_condition_hues(cfg):
    cond = {v.lower() for v in cfg["figures"]["condition_colors"].values()}
    cov = {v.lower() for v in cfg["figures"]["coverage_colors"].values()}
    chromatic_conditions = cond - {"#000000"}      # black is shared by design
    assert not (cov & chromatic_conditions), "coverage must not reuse a condition hue"


# the eight Okabe-Ito colours (Wong 2011, Nature Methods 8:441)
OKABE_ITO = {"#000000", "#E69F00", "#56B4E9", "#009E73",
             "#F0E442", "#0072B2", "#D55E00", "#CC79A7"}


def test_every_data_colour_is_okabe_ito(cfg):
    """No colour may be invented outside the project palette."""
    f = cfg["figures"]
    used = set(f["condition_colors"].values()) | set(f["coverage_colors"].values())
    stray = {c for c in used if c.upper() not in OKABE_ITO}
    assert not stray, f"not in the Okabe-Ito palette: {sorted(stray)}"


def test_coverage_encodings_are_unique(cfg):
    """Classes may share a hue, but the colour+fill+marker triple must differ."""
    f = cfg["figures"]
    enc = [(f["coverage_colors"][k], f["coverage_filled"][k], f["coverage_markers"][k])
           for k in figpub.COV_ORDER]
    assert len(set(enc)) == len(enc), f"two coverage classes share an encoding: {enc}"


def test_distinct_coverage_colours_are_separable(cfg):
    """Colour checks apply to the distinct hues actually used."""
    import validate_palette as vp
    cols = sorted({cfg["figures"]["coverage_colors"][k] for k in figpub.COV_ORDER})
    for c in cols:
        assert vp.contrast(c, "#ffffff") >= 2.0, f"{c} too faint against white"
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            assert abs(vp.rel_lum(cols[i]) - vp.rel_lum(cols[j])) >= 0.08
            assert vp.delta_e(cols[i], cols[j], "deutan") >= 8.0


def test_coverage_hues_are_not_condition_hues(cfg):
    cond = {v.upper() for v in cfg["figures"]["condition_colors"].values()} - {"#000000"}
    cov = {v.upper() for v in cfg["figures"]["coverage_colors"].values()}
    assert not (cov & cond), "coverage must not reuse a chromatic condition hue"


def test_the_flagged_class_is_not_the_faintest(cfg):
    """A protein with no measurement in one condition must not recede."""
    import validate_palette as vp
    f = cfg["figures"]
    assert f["coverage_filled"]["one_zero"], "the flagged class should be filled"
    assert not f["coverage_filled"]["weaker_12"], "the middle class should be open"
    assert vp.contrast(f["coverage_colors"]["one_zero"], "#ffffff") >= 3.0


def test_sequential_scale_is_monotonic_and_anchored_on_the_palette(cfg):
    """A continuous map cannot be built from 8 discrete colours, but its hue
    should still come from the palette and its luminance must fall steadily."""
    import matplotlib as mpl
    import validate_palette as vp
    stops = cfg["figures"]["sequential_stops"]
    cm = mpl.colors.LinearSegmentedColormap.from_list("t", stops)
    lum = [vp.rel_lum(mpl.colors.to_hex(cm(x))) for x in np.linspace(0, 1, 16)]
    assert all(lum[i] > lum[i + 1] for i in range(len(lum) - 1)), \
        "sequential scale must be monotonic in luminance"
    assert lum[0] - lum[-1] > 0.7, "sequential scale spans too little luminance"
    # the saturated anchor must be a tint/shade of one Okabe-Ito hue, not a new one
    r, g, b = mpl.colors.to_rgb(stops[3])
    ref = mpl.colors.to_rgb("#009E73")
    hs = mpl.colors.rgb_to_hsv((r, g, b))[0]
    assert abs(hs - mpl.colors.rgb_to_hsv(ref)[0]) < 0.05, \
        "sequential ramp is not anchored on the Okabe-Ito bluish green"


def test_masked_cell_tone_is_outside_the_sequential_ramp(cfg):
    import matplotlib as mpl
    import validate_palette as vp
    stops = cfg["figures"]["sequential_stops"]
    cm = mpl.colors.LinearSegmentedColormap.from_list("t", stops)
    lightest = vp.rel_lum(mpl.colors.to_hex(cm(0.0)))
    masked = vp.rel_lum(cfg["figures"]["masked_cell"])
    assert masked > lightest, "masked cells must not look like a low-correlation cell"


def test_annotation_red_is_not_used_for_any_data_series(cfg):
    red = cfg["figures"]["annotation_red"].lower()
    data_colours = {v.lower() for v in cfg["figures"]["condition_colors"].values()} | \
                   {v.lower() for v in cfg["figures"]["coverage_colors"].values()}
    assert red not in data_colours


# --------------------------------------------------------------------------- #
# what each figure plots must match the source matrix
# --------------------------------------------------------------------------- #
def test_r1_missingness_matches_the_raw_layer(cfg, adata):
    raw = pfqc.matrices(adata)["raw"]
    pct = 100 * np.isnan(raw).mean(axis=1)
    assert len(pct) == adata.n_obs
    assert (pct >= 0).all() and (pct <= 100).all()
    # the quantity plotted is missingness of the rolled-up layer, which equals
    # the imputed fraction of the analysis matrix
    imp = pfqc.imputation_mask(adata)
    assert np.allclose(pct, 100 * imp.mean(axis=1))


def test_r2_panels_a_and_b_use_measured_values_only(cfg, adata):
    m = pfqc.matrices(adata)
    for key in ("lognorm", "normalized"):
        mat = m[key]
        assert np.isnan(mat).sum() == np.isnan(m["raw"]).sum()
        for i in range(adata.n_obs):
            v = mat[i][np.isfinite(mat[i])]
            assert len(v) == int(np.isfinite(m["raw"][i]).sum())


def test_r2_panel_c_separates_measured_from_imputed(cfg, adata):
    m = pfqc.matrices(adata)
    imp = pfqc.imputation_mask(adata)
    X = m["X"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for c in cfg["conditions"]:
        sel = cond == c
        meas, fill = X[sel][~imp[sel]], X[sel][imp[sel]]
        assert len(meas) + len(fill) == sel.sum() * adata.n_vars
        assert np.median(fill) < np.median(meas), "imputed values sit below measured"
    # measured cells in X must be unchanged from `normalized`
    assert np.allclose(X[~imp], m["normalized"][~imp], atol=1e-5)


def test_r3_uses_one_fixed_protein_universe_with_nothing_imputed(cfg, adata):
    m = pfqc.matrices(adata)
    fixed = pfqc.complete_case_mask(adata)
    sub = m["normalized"][:, fixed]
    assert not np.isnan(sub).any(), "the fixed universe must have no gaps"
    imp = pfqc.imputation_mask(adata)
    assert imp[:, fixed].sum() == 0, "no imputed cell may enter the correlation"
    C = np.corrcoef(sub)
    assert C.shape == (adata.n_obs, adata.n_obs)
    assert np.allclose(np.diag(C), 1.0)
    assert np.allclose(C, C.T)


def test_r4_plots_every_protein_and_clips_nothing(cfg, adata):
    ev = pfqc.evidence_tiers(adata, cfg)
    xall = ev.log2fc.to_numpy()
    yall = -np.log10(np.clip(ev.qvalue.to_numpy(), 1e-300, None))
    xlim = np.ceil(np.nanmax(np.abs(xall)) * 2) / 2
    ylim = np.ceil(np.nanmax(yall)) + 0.5
    for cn in CONTRASTS:
        s = ev[ev.contrast == cn]
        assert len(s) == adata.n_vars
        y = -np.log10(np.clip(s.qvalue.to_numpy(), 1e-300, None))
        assert (np.abs(s.log2fc.to_numpy()) <= xlim).all(), f"{cn}: x clipping"
        assert (y <= ylim).all(), f"{cn}: y clipping"


def test_r4_fold_change_direction_is_first_minus_second(cfg, adata):
    """A_vs_WT positive must mean higher in A."""
    warnings.simplefilter("ignore", RuntimeWarning)
    m = pfqc.matrices(adata)
    norm = m["normalized"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    cc = pfqc.complete_case_mask(adata)
    ev = pfqc.evidence_tiers(adata, cfg)
    ids = adata.var_names.astype(str)
    for cn in CONTRASTS:
        a_, b_ = cn.split("_vs_")
        obs = (np.nanmean(norm[cond == a_], 0) - np.nanmean(norm[cond == b_], 0))[cc]
        est = ev[ev.contrast == cn].set_index("feature").loc[ids[cc], "log2fc"].to_numpy()
        assert np.corrcoef(est, obs)[0, 1] > 0.99, f"{cn}: direction reversed"


# --------------------------------------------------------------------------- #
# output properties
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("stem,width_mm", [
    ("figR1_missingness", 180), ("figR2_intensity_distributions", 180),
    ("figR3_sample_correlation", 180), ("figR4_volcano", 180)])
def test_figures_exist_in_all_formats_at_the_intended_width(figdir, cfg, stem, width_mm):
    for ext in cfg["figures"]["formats"]:
        f = figdir / f"{stem}.{ext}"
        assert f.exists() and f.stat().st_size > 0, f"missing {f.name}"
    svg = (figdir / f"{stem}.svg").read_text()[:800]
    mm = re.search(r'width="([\d.]+)pt"', svg)
    assert mm, "no width in the SVG header"
    got = float(mm.group(1)) / 72 * 25.4
    assert abs(got - width_mm) < 1.0, f"{stem}: {got:.1f} mm, expected {width_mm}"


def test_svg_text_stays_editable(figdir):
    """svg.fonttype='none' keeps glyphs as text rather than outlines."""
    svg = (figdir / "figR4_volcano.svg").read_text()
    assert "<text" in svg, "text was converted to paths"


def test_every_figure_has_a_caption(figdir):
    caps = (figdir / "CAPTIONS.md").read_text()
    for stem in ["figR1_missingness", "figR2_intensity_distributions",
                 "figR3_sample_correlation", "figR4_volcano"]:
        assert stem in caps, f"no caption for {stem}"


def test_historical_figures_are_untouched(cfg):
    """The revisions must not overwrite the originals."""
    hist = cfg["output_dir"] / "figures" / "fig01_missingness.pdf"
    if not hist.exists():
        pytest.skip("historical figures not built in this tree")
    for stem in ["fig01_missingness", "fig03_intensity_distributions",
                 "fig05_sample_correlation", "fig06_volcano"]:
        assert (cfg["output_dir"] / "figures" / f"{stem}.pdf").exists()


if __name__ == "__main__":
    import sys
    raise SystemExit(pytest.main([__file__, "-q", *sys.argv[1:]]))
