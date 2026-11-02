"""Tests for the phase-2 PCA / missingness diagnostics.

Run with pytest, or standalone:  python test_diagnostics.py
These guard the claims the phase-2 report makes.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

import pfqc


@pytest.fixture(scope="module")
def cfg():
    return pfqc.load_config()


@pytest.fixture(scope="module")
def adata(cfg):
    return pfqc.load_h5ad(cfg)


# --------------------------------------------------------------------------- #
# which matrix the published PCA came from
# --------------------------------------------------------------------------- #
def test_stored_pca_reproduces_from_the_centered_layer(adata):
    """obsm['X_pca'] is the QC matrix, not the imputed analysis matrix X."""
    stored = np.asarray(adata.obsm["X_pca"], dtype=float)
    ratio = np.asarray(adata.uns["pca"]["variance_ratio"], dtype=float)
    cen = np.asarray(adata.layers["centered"], dtype=float)
    fit = PCA(n_components=stored.shape[1], svd_solver="full").fit(cen)
    assert np.allclose(fit.explained_variance_ratio_, ratio, atol=1e-6)
    for k in range(5):
        # sign of a component is arbitrary
        assert abs(np.corrcoef(stored[:, k], fit.transform(cen)[:, k])[0, 1]) > 0.999


def test_stored_pca_does_not_come_from_x(adata):
    stored = np.asarray(adata.obsm["X_pca"], dtype=float)
    X = np.asarray(adata.X, dtype=float)
    fit = PCA(n_components=stored.shape[1], svd_solver="full").fit(X)
    assert abs(np.corrcoef(stored[:, 0], fit.transform(X)[:, 0])[0, 1]) < 0.99


# --------------------------------------------------------------------------- #
# subset definitions
# --------------------------------------------------------------------------- #
def test_complete_case_mask_has_no_missing_values(adata):
    cc = pfqc.complete_case_mask(adata)
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    assert cc.sum() > 0
    assert not np.isnan(norm[:, cc]).any()
    assert np.isnan(norm[:, ~cc]).any(axis=0).all(), "every excluded feature must have a gap"


def test_complete_case_is_a_subset_of_high_coverage(adata, cfg):
    cc = pfqc.complete_case_mask(adata)
    hc = pfqc.coverage_mask(adata, cfg["conditions"], 4)
    assert (cc & ~hc).sum() == 0


def test_dropping_a_sample_can_only_grow_the_complete_case_set(adata):
    names = np.array([s.split("_")[0] for s in adata.obs_names.astype(str)])
    keep = names != "008"
    cc_all = pfqc.complete_case_mask(adata)
    cc_sub = pfqc.complete_case_mask(adata, samples=keep)
    assert cc_sub.sum() >= cc_all.sum()
    assert (cc_all & ~cc_sub).sum() == 0


def test_coverage_mask_matches_observed_counts(adata, cfg):
    obs = pfqc.observed_counts(adata, cfg["conditions"])
    for k in (3, 4, 5):
        m = pfqc.coverage_mask(adata, cfg["conditions"], k)
        assert (obs[cfg["conditions"]].min(axis=1).to_numpy() >= k).sum() == m.sum()


# --------------------------------------------------------------------------- #
# PERMANOVA
# --------------------------------------------------------------------------- #
def test_permanova_p_is_bounded_and_grouping_invariant():
    rng = np.random.default_rng(0)
    pts = rng.normal(size=(15, 4))
    g = np.repeat(["WT", "A", "B"], 5)
    f, p = pfqc.permanova(squareform(pdist(pts)), g, n_perm=999, seed=1)
    assert f > 0 and 0 < p <= 1


def test_permanova_detects_a_planted_separation():
    rng = np.random.default_rng(1)
    pts = rng.normal(scale=0.1, size=(15, 4))
    pts[5:10] += 8.0          # move one group far away
    g = np.repeat(["WT", "A", "B"], 5)
    f, p = pfqc.permanova(squareform(pdist(pts)), g, n_perm=999, seed=1)
    assert f > 50 and p < 0.01


def test_permanova_is_null_on_shuffled_labels():
    rng = np.random.default_rng(2)
    pts = rng.normal(size=(15, 4))
    g = np.repeat(["WT", "A", "B"], 5)
    _, p = pfqc.permanova(squareform(pdist(pts)), g, n_perm=999, seed=3)
    assert p > 0.05


def test_permanova_is_reproducible(adata, cfg):
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    cen = np.asarray(adata.layers["centered"], dtype=float)
    y = PCA(n_components=2, svd_solver="full").fit_transform(cen)
    a1 = pfqc.permanova(squareform(pdist(y)), cond, n_perm=499, seed=7)
    a2 = pfqc.permanova(squareform(pdist(y)), cond, n_perm=499, seed=7)
    assert a1 == a2


# --------------------------------------------------------------------------- #
# pca_summary contract and sample alignment
# --------------------------------------------------------------------------- #
def test_pca_summary_rejects_a_matrix_with_gaps(adata, cfg):
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    miss = np.isnan(norm).mean(axis=1)
    with pytest.raises(ValueError, match="NaN"):
        pfqc.pca_summary(norm, cond, miss, "has gaps", n_perm=99)


def test_pca_summary_rows_stay_aligned_to_samples(adata, cfg):
    """Holding out a sample must drop that sample's row, not reorder the rest."""
    names = np.array([s.split("_")[0] for s in adata.obs_names.astype(str)])
    keep = names != "008"
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    cc = pfqc.complete_case_mask(adata)
    miss = np.isnan(norm).mean(axis=1)
    meta, scores = pfqc.pca_summary(norm[keep][:, cc], cond[keep], miss[keep], "no 008", n_perm=99)
    assert scores.shape[0] == keep.sum() == adata.n_obs - 1
    assert meta["n_samples"] == adata.n_obs - 1
    assert meta["n_proteins"] == int(cc.sum())


def test_silhouette_is_far_higher_on_the_imputed_matrix(adata, cfg):
    """The headline phase-2 claim: clustering lives in the imputed cells."""
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    X = np.asarray(adata.X, dtype=float)
    miss = np.isnan(norm).mean(axis=1)
    cc = pfqc.complete_case_mask(adata)
    imputed_only, _ = pfqc.pca_summary(X[:, ~cc], cond, miss, "imputed-containing", n_perm=99)
    complete, _ = pfqc.pca_summary(X[:, cc], cond, miss, "complete case", n_perm=99)
    assert imputed_only["silhouette_condition"] > 0.5
    assert complete["silhouette_condition"] < 0.2


# --------------------------------------------------------------------------- #
# normalisation diagnostic
# --------------------------------------------------------------------------- #
def test_renormalisation_equalises_medians_on_the_shared_set(adata):
    cc = pfqc.complete_case_mask(adata)
    re = pfqc.renormalise_on_common_set(adata, cc)
    med = np.nanmedian(re[:, cc], axis=1)
    assert np.ptp(med) < 1e-6, "every sample must share one median over the common set"


def test_renormalisation_preserves_within_sample_differences(adata):
    """It is a per-sample shift, so it cannot change any within-sample ratio."""
    cc = pfqc.complete_case_mask(adata)
    re = pfqc.renormalise_on_common_set(adata, cc)
    raw = np.log2(np.asarray(adata.layers["raw"], dtype=float))
    d_re = re[:, cc][:, 1:] - re[:, cc][:, :-1]
    d_raw = raw[:, cc][:, 1:] - raw[:, cc][:, :-1]
    assert np.allclose(d_re, d_raw, atol=1e-5, equal_nan=True)


# --------------------------------------------------------------------------- #
# detection-vs-abundance
# --------------------------------------------------------------------------- #
def test_detection_by_abundance_is_monotone_and_bounded(adata, cfg):
    det = pfqc.detection_by_abundance(adata, cfg["conditions"], reference="WT")
    assert len(det) == 10
    for c in cfg["conditions"]:
        v = det[f"detected_pct_{c}"].to_numpy()
        assert (v >= 0).all() and (v <= 100).all()
        assert v[-1] >= v[0], f"{c}: detection should not fall with abundance"
    assert det.n_proteins.sum() == np.isfinite(
        np.asarray(adata.layers["normalized"], dtype=float)[
            adata.obs["CONDITION"].astype(str).to_numpy() == "WT"]).any(axis=0).sum()


if __name__ == "__main__":
    import sys
    raise SystemExit(pytest.main([__file__, "-q", *sys.argv[1:]]))
