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
        "S4_significance_vs_evidence"]
FILT = ["F1_filtering_normalisation", "F2_missingness_abundance",
        "F3_filtering_volcano", "F4_contrast_filtering_volcano",
        "F5_refit_volcano"]
SUBDIR = {**{s: "main" for s in MAIN},
          **{s: "supplementary" for s in SUPP},
          **{s: "filtering" for s in FILT}}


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
    assert {c.upper() for c in used} <= F.OKABE_ITO


def test_conditions_keep_their_meaning(cfg):
    """WT black, A blue, B orange - fixed across the whole project."""
    assert cfg["figures"]["condition_colors"] == {
        "WT": "#000000", "A": "#0072B2", "B": "#E69F00"}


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
@pytest.mark.parametrize("stem", MAIN + SUPP + FILT)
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
    for stem in MAIN + SUPP + FILT:
        assert stem in caps, f"no caption for {stem}"


def test_no_figure_outside_the_declared_sets(figdir):
    """Keeps the collection from creeping back up."""
    found = {p.stem for p in figdir.rglob("*.pdf")}
    declared = set(MAIN + SUPP + FILT)
    assert found <= declared, f"unexpected figures: {sorted(found - declared)}"
    assert set(MAIN + SUPP) <= found, f"missing figures: {sorted(set(MAIN+SUPP) - found)}"
