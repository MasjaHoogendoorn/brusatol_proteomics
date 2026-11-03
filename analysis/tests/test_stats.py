"""Scientific calculations: subsets, PERMANOVA, normalisation, proDA outputs."""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.distance import pdist, squareform
from sklearn.decomposition import PCA

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pfx

CONTRASTS = ["A_vs_WT", "B_vs_WT", "A_vs_B"]
SHORT = ["normA_all15", "normA_no008", "normB_all15", "normB_no008"]


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config()


@pytest.fixture(scope="session")
def adata(cfg):
    return pfx.load_h5ad(cfg)


def _need(p: Path):
    if not p.exists():
        pytest.skip(f"{p.name} not built yet; run the workflow first")
    return p


# --------------------------------------------------------------------------- #
# protein subsets
# --------------------------------------------------------------------------- #
def test_complete_case_mask_has_no_gaps(adata):
    cc = pfx.complete_case_mask(adata)
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    assert cc.sum() == 2117
    assert not np.isnan(norm[:, cc]).any()
    assert np.isnan(norm[:, ~cc]).any(axis=0).all()


def test_complete_case_is_a_subset_of_high_coverage(adata, cfg):
    cc = pfx.complete_case_mask(adata)
    hc = pfx.coverage_mask(adata, cfg["conditions"], 4)
    assert (cc & ~hc).sum() == 0


def test_dropping_a_sample_can_only_grow_the_complete_case_set(adata):
    names = np.array([s.split("_")[0] for s in adata.obs_names.astype(str)])
    keep = names != "008"
    a, b = pfx.complete_case_mask(adata), pfx.complete_case_mask(adata, samples=keep)
    assert b.sum() >= a.sum() and (a & ~b).sum() == 0


def test_coverage_mask_matches_observed_counts(adata, cfg):
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for k in (3, 4, 5):
        m = pfx.coverage_mask(adata, cfg["conditions"], k)
        assert (obs[cfg["conditions"]].min(axis=1).to_numpy() >= k).sum() == m.sum()


# --------------------------------------------------------------------------- #
# PERMANOVA and PCA
# --------------------------------------------------------------------------- #
def test_permanova_detects_a_planted_separation_and_is_null_otherwise():
    rng = np.random.default_rng(1)
    g = np.repeat(["WT", "A", "B"], 5)
    pts = rng.normal(scale=0.1, size=(15, 4))
    pts[5:10] += 8.0
    f, p = pfx.permanova(squareform(pdist(pts)), g, n_perm=999, seed=1)
    assert f > 50 and p < 0.01
    _, p0 = pfx.permanova(squareform(pdist(rng.normal(size=(15, 4)))), g,
                          n_perm=999, seed=3)
    assert p0 > 0.05


def test_permanova_is_reproducible(adata):
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    y = PCA(n_components=2, svd_solver="full").fit_transform(
        np.asarray(adata.layers["centered"], dtype=float))
    d = squareform(pdist(y))
    assert pfx.permanova(d, cond, 499, 7) == pfx.permanova(d, cond, 499, 7)


def test_pca_summary_rejects_gaps_and_keeps_rows_aligned(adata, cfg):
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    miss = np.isnan(norm).mean(axis=1)
    with pytest.raises(ValueError, match="NaN"):
        pfx.pca_summary(norm, cond, miss, "has gaps", n_perm=99)
    names = np.array([s.split("_")[0] for s in adata.obs_names.astype(str)])
    keep = names != "008"
    cc = pfx.complete_case_mask(adata)
    meta, sc = pfx.pca_summary(norm[keep][:, cc], cond[keep], miss[keep], "x", n_perm=99)
    assert sc.shape[0] == adata.n_obs - 1 == meta["n_samples"]
    assert meta["n_proteins"] == int(cc.sum())


def test_clustering_lives_in_the_imputed_cells(adata, cfg):
    """The headline preprocessing claim."""
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    norm = np.asarray(adata.layers["normalized"], dtype=float)
    X = np.asarray(adata.X, dtype=float)
    miss = np.isnan(norm).mean(axis=1)
    cc = pfx.complete_case_mask(adata)
    imputed, _ = pfx.pca_summary(X[:, ~cc], cond, miss, "imputed", n_perm=99)
    complete, _ = pfx.pca_summary(X[:, cc], cond, miss, "complete", n_perm=99)
    assert imputed["silhouette_condition"] > 0.5
    assert complete["silhouette_condition"] < 0.2


# --------------------------------------------------------------------------- #
# normalisation
# --------------------------------------------------------------------------- #
def test_renormalisation_equalises_medians_and_preserves_differences(adata):
    cc = pfx.complete_case_mask(adata)
    re = pfx.renormalise_on_common_set(adata, cc)
    assert np.ptp(np.nanmedian(re[:, cc], axis=1)) < 1e-6
    raw = np.log2(np.asarray(adata.layers["raw"], dtype=float))
    assert np.allclose(re[:, cc][:, 1:] - re[:, cc][:, :-1],
                       raw[:, cc][:, 1:] - raw[:, cc][:, :-1], atol=1e-5, equal_nan=True)


def test_the_two_normalisations_differ_by_a_constant_for_complete_proteins(adata):
    warnings.simplefilter("ignore", RuntimeWarning)
    m = pfx.matrices(adata)
    ln, nm = m["lognorm"], m["normalized"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    shared = ~np.isnan(ln).any(axis=0)
    B = ln - (np.nanmedian(ln[:, shared], axis=1)
              - np.nanmedian(ln[:, shared]))[:, None]
    for a_, b_ in [("A", "WT"), ("B", "WT"), ("A", "B")]:
        fa = np.nanmean(nm[cond == a_], 0) - np.nanmean(nm[cond == b_], 0)
        fb = np.nanmean(B[cond == a_], 0) - np.nanmean(B[cond == b_], 0)
        assert (fb - fa)[shared].std() < 1e-5


def test_detection_by_abundance_is_bounded_and_monotone(adata, cfg):
    det = pfx.detection_by_abundance(adata, cfg["conditions"], reference="WT")
    assert len(det) == 10
    for c in cfg["conditions"]:
        v = det[f"detected_pct_{c}"].to_numpy()
        assert (v >= 0).all() and (v <= 100).all() and v[-1] >= v[0]


# --------------------------------------------------------------------------- #
# matrices handed to R, and what came back
# --------------------------------------------------------------------------- #
def test_exported_matrices_keep_na_and_leak_no_imputed_value(cfg, adata):
    d = cfg["output_dir"] / "differential" / "input"
    meta = pd.read_csv(_need(d / "sample_metadata.tsv"), sep="\t", dtype=str)
    miss = np.isnan(np.asarray(adata.layers["normalized"], dtype=float))
    for tag in ("A_proteoflux", "B_shared"):
        df = pd.read_csv(d / f"matrix_{tag}.tsv", sep="\t", index_col=0,
                         dtype={"protein_id": str})
        assert df.shape == (adata.n_vars, adata.n_obs)
        assert list(df.columns) == meta["sample"].tolist()
        assert list(df.index) == list(adata.var_names.astype(str))
        assert np.array_equal(df.isna().to_numpy().T, miss), f"{tag} leaked imputed values"


def test_contrast_signs_match_observed_condition_means(cfg, adata):
    warnings.simplefilter("ignore", RuntimeWarning)
    f = _need(cfg["output_dir"] / "differential" / "fits" /
              "proda_1_normA_all15_results.tsv")
    r = pd.read_csv(f, sep="\t", dtype={"protein_id": str})
    nm = np.asarray(adata.layers["normalized"], dtype=float)
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    ids = adata.var_names.astype(str)
    cc = pfx.complete_case_mask(adata)
    for cn in CONTRASTS:
        a_, b_ = cn.split("_vs_")
        obs = (np.nanmean(nm[cond == a_], 0) - np.nanmean(nm[cond == b_], 0))[cc]
        est = r[r.contrast == cn].set_index("protein_id").loc[ids[cc], "log2fc"].to_numpy()
        assert np.corrcoef(est, obs)[0, 1] > 0.99, f"{cn}: direction reversed"
        assert abs(np.median(est - obs)) < 0.05


def test_the_14_sample_fits_dropped_only_008_and_kept_the_protein_universe(cfg):
    info = pd.read_csv(_need(cfg["output_dir"] / "differential" / "fit_info.csv"),
                       dtype={"dropped_sample": str}).set_index("label")
    assert info.loc["1_normA_all15", "n_samples"] == 15
    assert info.loc["2_normA_no008", "n_samples"] == 14
    assert set(info.dropped_sample) == {"none", "008"}
    assert (info.n_proteins == info.n_proteins.iloc[0]).all()


def test_integrated_table_is_complete_and_labels_are_exclusive(cfg, adata):
    t = pd.read_csv(_need(cfg["output_dir"] / "differential" /
                          "integrated_results.csv.gz"), dtype={"protein_id": str})
    assert len(t) == 3 * adata.n_vars and set(t.contrast) == set(CONTRASTS)
    for cn in CONTRASTS:
        s = t[t.contrast == cn]
        assert s.protein_id.is_unique
        assert set(s.protein_id) == set(adata.var_names.astype(str))
    for s_ in SHORT:
        assert f"proda_{s_}_log2fc" in t.columns and f"proda_{s_}_qvalue" in t.columns
    allowed = {"stable effect estimate", "intermediate", "direction-unstable",
               "normalisation-sensitive", "sample-008-sensitive",
               "insufficient evidence", "not estimable"}
    assert set(t.sensitivity_label) <= allowed
    assert (t.loc[t.sensitivity_label == "insufficient evidence", "min_observed"] < 3).all()


def test_observation_counts_use_the_per_condition_minimum(cfg, adata):
    t = pd.read_csv(_need(cfg["output_dir"] / "differential" /
                          "integrated_results.csv.gz"), dtype={"protein_id": str})
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for cn in CONTRASTS:
        s = t[t.contrast == cn].set_index("protein_id").loc[adata.var_names.astype(str)]
        a_, b_ = cn.split("_vs_")
        assert (s.min_observed.to_numpy()
                == np.minimum(obs[a_].to_numpy(), obs[b_].to_numpy())).all()


def test_proda_is_not_merely_conservative(cfg):
    """On proteins measured everywhere, proDA must match a plain t-test."""
    b = pd.read_csv(_need(cfg["output_dir"] / "differential" /
                          "complete_case_benchmark.csv"))
    assert (b.logfc_correlation_proda_vs_observed > 0.99).all()
    assert (abs(b.proda_median_se - b.ttest_median_se) < 0.1).all()
    assert (b.proda_bh_q_lt_005_matched_universe >= b.ttest_bh_q_lt_005).all()
