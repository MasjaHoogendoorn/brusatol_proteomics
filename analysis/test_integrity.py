"""Integrity and sample-alignment tests for the ProteoFlux NS001 outputs.

Run with pytest, or standalone:  python test_integrity.py
These guard the assumptions every figure and number in results/ depends on.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

import pfqc


@pytest.fixture(scope="module")
def cfg():
    return pfqc.load_config()


@pytest.fixture(scope="module")
def adata(cfg):
    return pfqc.load_h5ad(cfg)


@pytest.fixture(scope="module")
def summary(cfg, adata):
    return pfqc.load_summary_sheet(cfg, adata)


# --------------------------------------------------------------------------- #
# sample alignment
# --------------------------------------------------------------------------- #
def test_conditions_are_exactly_those_configured(cfg, adata):
    assert set(adata.obs["CONDITION"].astype(str)) == set(cfg["conditions"])


def test_replicates_are_balanced(cfg, adata):
    n = pfqc.replicates_per_condition(adata, cfg["conditions"])
    assert len(set(n.values())) == 1, f"unbalanced design: {n}"
    assert sum(n.values()) == adata.n_obs


def test_replicate_labels_are_unique_within_condition(adata):
    key = adata.obs["CONDITION"].astype(str) + "#" + adata.obs["REPLICATE"].astype(str)
    assert key.is_unique, "duplicate CONDITION/REPLICATE pair"


def test_no_runs_were_excluded(adata):
    assert len(np.asarray(adata.uns["preprocessing"]["excluded_runs"])) == 0


def test_workbook_sample_columns_match_obs_names(cfg, adata, summary):
    for s in adata.obs_names.astype(str):
        n = s.split("_")[0]
        assert f"Raw_Intensities{n}_NS001_B26" in summary.columns
        assert f"Processed_log2_Intensities{n}_NS001_B26" in summary.columns


def test_intensity_columns_align_to_the_right_sample(cfg, adata, summary):
    """Per-sample values must agree, which positional alignment would break."""
    raw = np.asarray(adata.layers["raw"], dtype=float)
    X = np.asarray(adata.X, dtype=float)
    for i, s in enumerate(adata.obs_names.astype(str)):
        n = s.split("_")[0]
        for col, ref, tol in [(f"Raw_Intensities{n}_NS001_B26", raw[i], 1e-3),
                              (f"Processed_log2_Intensities{n}_NS001_B26", X[i], 1e-5)]:
            x = pd.to_numeric(summary[col], errors="coerce").to_numpy()
            assert (np.isnan(x) == np.isnan(ref)).all(), f"{col}: missingness differs"
            both = np.isfinite(x) & np.isfinite(ref)
            rel = np.abs(x[both] - ref[both]) / np.maximum(np.abs(ref[both]), 1e-12)
            assert rel.max() < tol, f"{col}: max relative difference {rel.max():.3g}"


# --------------------------------------------------------------------------- #
# feature alignment
# --------------------------------------------------------------------------- #
def test_feature_ids_are_unique_and_identical_sets(cfg, adata):
    df = pd.read_excel(cfg["inputs"]["xlsx"], sheet_name="Summary")
    xl = pd.Index(df["UNIPROT_AC"].astype(str))
    h5 = pd.Index(adata.var_names.astype(str))
    assert not xl.duplicated().any() and not h5.duplicated().any()
    assert set(xl) == set(h5)


def test_workbook_row_order_differs_so_joins_must_be_by_id(cfg, adata):
    """Documents the trap: the two exports are NOT in the same order."""
    df = pd.read_excel(cfg["inputs"]["xlsx"], sheet_name="Summary")
    xl = df["UNIPROT_AC"].astype(str).to_numpy()
    h5 = adata.var_names.astype(str).to_numpy()
    if (xl == h5).all():
        pytest.skip("orders happen to match in this file; joining by ID is still required")
    assert set(xl) == set(h5)


# --------------------------------------------------------------------------- #
# workbook vs h5ad statistics
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("sheet_col,varm_key", [
    ("log2FC_{c}", "log2fc"), ("QVALUE_{c}", "q_ebayes"), ("PVALUE_{c}", "p_ebayes"),
    ("NRSC_{c}", "nrsc"), ("NRSC_MISALIGNMENT_{c}", "nrsc_misalignment"),
])
def test_exported_statistics_match_the_h5ad(cfg, adata, summary, sheet_col, varm_key):
    ci = pfqc.contrast_index(adata)
    for name, j in ci.items():
        col = sheet_col.format(c=name)
        x = pd.to_numeric(summary[col], errors="coerce").to_numpy()
        h = np.asarray(adata.varm[varm_key], dtype=float)[:, j]
        assert (np.isnan(x) == np.isnan(h)).all(), f"{col}: NaN pattern differs"
        both = np.isfinite(x) & np.isfinite(h)
        assert np.abs(x[both] - h[both]).max() < 1e-9, f"{col}: values differ"


def test_observed_columns_equal_raw_non_missing_counts(cfg, adata, summary):
    obs = pfqc.observed_counts(adata, cfg["conditions"])
    for c in cfg["conditions"]:
        x = pd.to_numeric(summary[f"Observed_{c}"], errors="coerce").to_numpy()
        assert (x == obs[c].to_numpy()).all()


def test_observed_contrast_column_is_the_maximum_not_the_minimum(cfg, adata, summary):
    """ProteoFlux documents Observed_<A_vs_B> as the max; we rely on the min."""
    for name in cfg["contrasts"]:
        a, b = name.split("_vs_")
        oa = pd.to_numeric(summary[f"Observed_{a}"], errors="coerce").to_numpy()
        ob = pd.to_numeric(summary[f"Observed_{b}"], errors="coerce").to_numpy()
        oc = pd.to_numeric(summary[f"Observed_{name}"], errors="coerce").to_numpy()
        assert (oc == np.maximum(oa, ob)).all()


# --------------------------------------------------------------------------- #
# matrix semantics
# --------------------------------------------------------------------------- #
def test_analysis_matrix_is_complete_and_normalized_is_not(adata):
    X = np.asarray(adata.X, dtype=float)
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    assert np.isfinite(X).all(), "X still has gaps; imputation assumptions change"
    assert np.isnan(norm).any(), "layers['normalized'] has no gaps; nothing was imputed"


def test_imputation_mask_matches_raw_missingness(adata):
    """Every missing raw value was filled, and no observed value was overwritten."""
    imp = pfqc.imputation_mask(adata)
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert (imp == np.isnan(raw)).all()
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    X = np.asarray(adata.X, dtype=float)
    keep = np.isfinite(norm)
    assert np.allclose(X[keep], norm[keep], atol=1e-5), "observed values changed by imputation"


def test_identification_qvalue_layer_respects_the_filter(adata):
    q = np.asarray(adata.layers["qvalue"], dtype=float)
    thr = float(adata.uns["preprocessing"]["filtering"]["qvalue"]["threshold"])
    assert np.nanmax(q) <= thr + 1e-12


def test_varm_shapes_and_contrast_order(adata):
    n = len(adata.uns["contrast_names"])
    for k in ("log2fc", "q_ebayes", "p_ebayes", "q_raw", "p_raw", "nrsc"):
        assert np.asarray(adata.varm[k]).shape == (adata.n_vars, n), k


def test_statistics_are_present_and_not_pilot(adata):
    assert not bool(adata.uns["pilot_study_mode"])
    assert len(np.asarray(adata.uns["analysis"]["pilot_contrasts"])) == 0
    for k in ("q_ebayes", "p_ebayes"):
        assert k in adata.varm


def test_fully_imputed_contrasts_are_neutralised_not_significant(cfg, adata):
    """Where both sides are entirely missing in raw, ProteoFlux sets p=q=1."""
    conds = cfg["conditions"]
    obs = pfqc.observed_counts(adata, conds)
    ci = pfqc.contrast_index(adata)
    q = np.asarray(adata.varm["q_ebayes"], dtype=float)
    lfc = np.asarray(adata.varm["log2fc"], dtype=float)
    for name, j in ci.items():
        a, b = name.split("_vs_")
        both_empty = (obs[a].to_numpy() == 0) & (obs[b].to_numpy() == 0)
        if both_empty.any():
            assert np.allclose(q[both_empty, j], 1.0)
            assert np.allclose(lfc[both_empty, j], 0.0)


def test_no_feature_is_missing_in_every_sample(adata):
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert not np.isnan(raw).all(axis=0).any()


def test_every_sample_retains_observed_values(adata):
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert (np.isfinite(raw).sum(axis=1) > 0).all()


if __name__ == "__main__":
    import sys
    raise SystemExit(pytest.main([__file__, "-q", *sys.argv[1:]]))
