"""Tests for the phase-3 normalisation and proDA reanalysis.

Run with pytest, or standalone:  python test_proda.py

The matrix-level tests run always. Tests that need the proDA output are skipped
when it has not been produced yet, so the suite is usable before the R step.
"""
from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import pfqc

CONTRASTS = ["A_vs_WT", "B_vs_WT", "A_vs_B"]
SHORT = ["normA_all15", "normA_no008", "normB_all15", "normB_no008"]


@pytest.fixture(scope="module")
def cfg():
    return pfqc.load_config()


@pytest.fixture(scope="module")
def adata(cfg):
    return pfqc.load_h5ad(cfg)


@pytest.fixture(scope="module")
def proda_dir(cfg):
    return cfg["output_dir"] / "proda"


def _need(path: Path):
    if not path.exists():
        pytest.skip(f"{path.name} not built yet; run 06/07/08 first")
    return path


# --------------------------------------------------------------------------- #
# matrix semantics the whole phase rests on
# --------------------------------------------------------------------------- #
def test_lognorm_is_log2_of_raw(adata):
    m = pfqc.matrices(adata)
    ok = np.isfinite(m["raw"]) & (m["raw"] > 0)
    assert np.abs(np.log2(m["raw"][ok]) - m["lognorm"][ok]).max() < 1e-3


def test_proteoflux_normalisation_is_a_per_sample_constant(adata):
    m = pfqc.matrices(adata)
    diff = m["lognorm"] - m["normalized"]
    for i in range(adata.n_obs):
        d = diff[i][np.isfinite(diff[i])]
        assert d.std() < 1e-5, f"sample {i}: normalisation is not a pure shift"


def test_all_layers_share_the_missingness_pattern(adata):
    m = pfqc.matrices(adata)
    assert np.array_equal(np.isnan(m["raw"]), np.isnan(m["lognorm"]))
    assert np.array_equal(np.isnan(m["raw"]), np.isnan(m["normalized"]))
    assert not np.isnan(np.asarray(adata.X, float)).any()


# --------------------------------------------------------------------------- #
# Strategy B offsets
# --------------------------------------------------------------------------- #
def test_shared_reference_set_is_derived_without_imputed_values(adata):
    m = pfqc.matrices(adata)
    shared = ~np.isnan(m["lognorm"]).any(axis=0)
    assert shared.sum() == 2117
    assert np.array_equal(shared, pfqc.complete_case_mask(adata))
    assert not np.isnan(m["lognorm"][:, shared]).any()


def test_strategy_b_equalises_medians_and_preserves_na(adata):
    m = pfqc.matrices(adata)
    ln = m["lognorm"]
    shared = ~np.isnan(ln).any(axis=0)
    off = np.nanmedian(ln[:, shared], axis=1) - np.nanmedian(ln[:, shared])
    B = ln - off[:, None]
    assert np.array_equal(np.isnan(B), np.isnan(ln))
    assert np.ptp(np.nanmedian(B[:, shared], axis=1)) < 1e-9


def test_strategy_b_is_a_pure_shift_so_within_sample_differences_are_untouched(adata):
    m = pfqc.matrices(adata)
    ln = m["lognorm"]
    shared = ~np.isnan(ln).any(axis=0)
    off = np.nanmedian(ln[:, shared], axis=1) - np.nanmedian(ln[:, shared])
    B = ln - off[:, None]
    d_b, d_l = B[:, 1:] - B[:, :-1], ln[:, 1:] - ln[:, :-1]
    assert np.allclose(d_b, d_l, atol=1e-6, equal_nan=True)


def test_the_two_normalisations_differ_by_a_constant_for_complete_proteins(adata):
    """Pinned because every downstream fold-change claim depends on it."""
    warnings.simplefilter("ignore", RuntimeWarning)
    m = pfqc.matrices(adata)
    ln, nm = m["lognorm"], m["normalized"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    shared = ~np.isnan(ln).any(axis=0)
    off = np.nanmedian(ln[:, shared], axis=1) - np.nanmedian(ln[:, shared])
    B = ln - off[:, None]
    for a_, b_ in [("A", "WT"), ("B", "WT"), ("A", "B")]:
        fa = np.nanmean(nm[cond == a_], 0) - np.nanmean(nm[cond == b_], 0)
        fb = np.nanmean(B[cond == a_], 0) - np.nanmean(B[cond == b_], 0)
        assert (fb - fa)[shared].std() < 1e-5


# --------------------------------------------------------------------------- #
# the matrices handed to R
# --------------------------------------------------------------------------- #
def test_exported_matrices_are_proteins_by_samples_and_keep_na(cfg, adata, proda_dir):
    meta = pd.read_csv(_need(proda_dir / "input" / "sample_metadata.tsv"), sep="\t", dtype=str)
    m = pfqc.matrices(adata)
    for tag, ref in [("A_proteoflux", m["normalized"]), ("B_shared", None)]:
        df = pd.read_csv(proda_dir / "input" / f"matrix_{tag}.tsv", sep="\t",
                         index_col=0, dtype={"protein_id": str})
        assert df.shape == (adata.n_vars, adata.n_obs), f"{tag}: orientation"
        assert list(df.columns) == meta["sample"].tolist(), f"{tag}: sample order"
        assert list(df.index) == list(adata.var_names.astype(str)), f"{tag}: protein order"
        assert int(df.isna().to_numpy().sum()) == int(np.isnan(m["lognorm"]).sum())
        if ref is not None:
            assert np.allclose(df.to_numpy().T, ref, atol=1e-5, equal_nan=True)


def test_exported_matrices_contain_no_imputed_values(cfg, adata, proda_dir):
    """A cell missing in `normalized` must still be missing in both exports."""
    m = pfqc.matrices(adata)
    miss = np.isnan(m["normalized"])
    for tag in ("A_proteoflux", "B_shared"):
        df = pd.read_csv(_need(proda_dir / "input" / f"matrix_{tag}.tsv"), sep="\t",
                         index_col=0, dtype={"protein_id": str})
        assert np.array_equal(df.isna().to_numpy().T, miss), f"{tag} leaked imputed values"


# --------------------------------------------------------------------------- #
# proDA output
# --------------------------------------------------------------------------- #
def test_every_fit_covers_all_proteins_and_contrasts(cfg, adata, proda_dir):
    for label in ["1_normA_all15", "2_normA_no008", "3_normB_all15", "4_normB_no008"]:
        f = _need(proda_dir / "fits" / f"proda_{label}_results.tsv")
        r = pd.read_csv(f, sep="\t", dtype={"protein_id": str})
        assert set(r.contrast) == set(CONTRASTS)
        assert len(r) == 3 * adata.n_vars
        for cn in CONTRASTS:
            ids = r[r.contrast == cn].protein_id
            assert ids.is_unique
            assert set(ids) == set(adata.var_names.astype(str))


def test_contrast_signs_match_observed_condition_means(cfg, adata, proda_dir):
    """A_vs_WT must be A minus WT, not the reverse."""
    warnings.simplefilter("ignore", RuntimeWarning)
    f = _need(proda_dir / "fits" / "proda_1_normA_all15_results.tsv")
    r = pd.read_csv(f, sep="\t", dtype={"protein_id": str})
    m = pfqc.matrices(adata)
    nm = m["normalized"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    ids = adata.var_names.astype(str)
    cc = pfqc.complete_case_mask(adata)
    for cn in CONTRASTS:
        a_, b_ = cn.split("_vs_")
        obs = (np.nanmean(nm[cond == a_], 0) - np.nanmean(nm[cond == b_], 0))[cc]
        est = r[r.contrast == cn].set_index("protein_id").loc[ids[cc], "log2fc"].to_numpy()
        assert np.corrcoef(est, obs)[0, 1] > 0.99, f"{cn}: sign or orientation wrong"
        assert abs(np.median(est - obs)) < 0.05


def test_the_14_sample_fits_dropped_only_sample_008(cfg, proda_dir):
    info = pd.read_csv(_need(proda_dir / "fit_info.csv"), dtype={"dropped_sample": str})
    by = info.set_index("label")
    assert by.loc["1_normA_all15", "n_samples"] == 15
    assert by.loc["2_normA_no008", "n_samples"] == 14
    assert by.loc["3_normB_all15", "n_samples"] == 15
    assert by.loc["4_normB_no008", "n_samples"] == 14
    assert set(by.dropped_sample) == {"none", "008"}
    assert (by.n_proteins == by.n_proteins.iloc[0]).all(), "protein universe must not change"


def test_integrated_table_is_complete_and_joined_by_id(cfg, adata, proda_dir):
    f = _need(proda_dir / "integrated_results.csv.gz")
    t = pd.read_csv(f, dtype={"protein_id": str})
    assert len(t) == 3 * adata.n_vars
    assert set(t.contrast) == set(CONTRASTS)
    for cn in CONTRASTS:
        s = t[t.contrast == cn]
        assert s.protein_id.is_unique
        assert set(s.protein_id) == set(adata.var_names.astype(str))
    for s in SHORT:
        assert f"proda_{s}_log2fc" in t.columns and f"proda_{s}_qvalue" in t.columns


def test_observation_counts_in_the_table_match_the_h5ad(cfg, adata, proda_dir):
    t = pd.read_csv(_need(proda_dir / "integrated_results.csv.gz"), dtype={"protein_id": str})
    obs = pfqc.observed_counts(adata, cfg["conditions"])
    for cn in CONTRASTS:
        s = t[t.contrast == cn].set_index("protein_id").loc[adata.var_names.astype(str)]
        a_, b_ = cn.split("_vs_")
        assert (s.min_observed.to_numpy()
                == np.minimum(obs[a_].to_numpy(), obs[b_].to_numpy())).all()


def test_sensitivity_labels_are_exclusive_and_cover_everything(cfg, proda_dir):
    t = pd.read_csv(_need(proda_dir / "integrated_results.csv.gz"), dtype={"protein_id": str})
    assert t.sensitivity_label.notna().all()
    allowed = {"stable effect estimate", "intermediate", "direction-unstable",
               "normalisation-sensitive", "sample-008-sensitive",
               "insufficient evidence", "not estimable"}
    assert set(t.sensitivity_label) <= allowed


def test_insufficient_evidence_label_matches_its_definition(cfg, proda_dir):
    t = pd.read_csv(_need(proda_dir / "integrated_results.csv.gz"), dtype={"protein_id": str})
    lab = t.sensitivity_label == "insufficient evidence"
    assert (t.loc[lab, "min_observed"] < 3).all()


def test_proda_agrees_with_an_ordinary_t_test_where_nothing_is_missing(cfg, proda_dir):
    """Guards the central claim that proDA is not simply conservative."""
    b = pd.read_csv(_need(proda_dir / "complete_case_benchmark.csv"))
    assert (b.logfc_correlation_proda_vs_observed > 0.99).all()
    assert (abs(b.proda_median_se - b.ttest_median_se) < 0.1).all()
    assert (b.proda_bh_q_lt_005_matched_universe >= b.ttest_bh_q_lt_005).all()


if __name__ == "__main__":
    import sys
    raise SystemExit(pytest.main([__file__, "-q", *sys.argv[1:]]))
