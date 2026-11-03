"""Data integrity, sample alignment and matrix semantics.

Everything downstream assumes these hold. Run from the analysis directory:
    python -m pytest tests -q
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pfx


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config()


@pytest.fixture(scope="session")
def adata(cfg):
    return pfx.load_h5ad(cfg)


@pytest.fixture(scope="session")
def summary(cfg, adata):
    return pfx.load_summary_sheet(cfg, adata)


# --------------------------------------------------------------------------- #
# design and sample alignment
# --------------------------------------------------------------------------- #
def test_conditions_and_balance(cfg, adata):
    assert set(adata.obs["CONDITION"].astype(str)) == set(cfg["conditions"])
    n = pfx.replicates_per_condition(adata, cfg["conditions"])
    assert len(set(n.values())) == 1 and sum(n.values()) == adata.n_obs


def test_replicate_labels_unique_and_no_runs_excluded(adata):
    key = adata.obs["CONDITION"].astype(str) + "#" + adata.obs["REPLICATE"].astype(str)
    assert key.is_unique
    assert len(np.asarray(adata.uns["preprocessing"]["excluded_runs"])) == 0


def test_intensity_columns_align_to_the_right_sample(adata, summary):
    """Per-sample values must agree; positional alignment would break this."""
    raw = np.asarray(adata.layers["raw"], dtype=float)
    X = np.asarray(adata.X, dtype=float)
    for i, s in enumerate(adata.obs_names.astype(str)):
        n = s.split("_")[0]
        for col, ref, tol in [(f"Raw_Intensities{n}_NS001_B26", raw[i], 1e-3),
                              (f"Processed_log2_Intensities{n}_NS001_B26", X[i], 1e-5)]:
            x = pd.to_numeric(summary[col], errors="coerce").to_numpy()
            assert (np.isnan(x) == np.isnan(ref)).all(), f"{col}: missingness differs"
            both = np.isfinite(x) & np.isfinite(ref)
            assert (np.abs(x[both] - ref[both])
                    / np.maximum(np.abs(ref[both]), 1e-12)).max() < tol


def test_feature_ids_unique_and_joined_by_id_not_position(cfg, adata):
    df = pd.read_excel(cfg["inputs"]["xlsx"], sheet_name="Summary")
    xl = pd.Index(df["UNIPROT_AC"].astype(str))
    h5 = pd.Index(adata.var_names.astype(str))
    assert not xl.duplicated().any() and not h5.duplicated().any()
    assert set(xl) == set(h5)


@pytest.mark.parametrize("col,key", [
    ("log2FC_{c}", "log2fc"), ("QVALUE_{c}", "q_ebayes"), ("PVALUE_{c}", "p_ebayes"),
    ("NRSC_{c}", "nrsc"), ("NRSC_MISALIGNMENT_{c}", "nrsc_misalignment")])
def test_workbook_statistics_match_the_h5ad(adata, summary, col, key):
    for name, j in pfx.contrast_index(adata).items():
        x = pd.to_numeric(summary[col.format(c=name)], errors="coerce").to_numpy()
        h = np.asarray(adata.varm[key], dtype=float)[:, j]
        assert (np.isnan(x) == np.isnan(h)).all()
        both = np.isfinite(x) & np.isfinite(h)
        assert np.abs(x[both] - h[both]).max() < 1e-9


# --------------------------------------------------------------------------- #
# matrix semantics
# --------------------------------------------------------------------------- #
def test_lognorm_is_log2_of_raw(adata):
    m = pfx.matrices(adata)
    ok = np.isfinite(m["raw"]) & (m["raw"] > 0)
    assert np.abs(np.log2(m["raw"][ok]) - m["lognorm"][ok]).max() < 1e-3


def test_proteoflux_normalisation_is_a_per_sample_constant(adata):
    m = pfx.matrices(adata)
    d = m["lognorm"] - m["normalized"]
    for i in range(adata.n_obs):
        v = d[i][np.isfinite(d[i])]
        assert v.std() < 1e-5


def test_all_layers_share_the_missingness_pattern(adata):
    m = pfx.matrices(adata)
    assert np.array_equal(np.isnan(m["raw"]), np.isnan(m["lognorm"]))
    assert np.array_equal(np.isnan(m["raw"]), np.isnan(m["normalized"]))
    assert not np.isnan(np.asarray(adata.X, float)).any()


def test_imputation_mask_matches_raw_missingness(adata):
    imp = pfx.imputation_mask(adata)
    m = pfx.matrices(adata)
    assert (imp == np.isnan(m["raw"])).all()
    keep = np.isfinite(m["normalized"])
    assert np.allclose(np.asarray(adata.X, float)[keep], m["normalized"][keep], atol=1e-5)


def test_stored_pca_comes_from_centered_not_from_x(adata):
    """The published QC embedding is layers['centered'], not the analysis matrix."""
    from sklearn.decomposition import PCA
    stored = np.asarray(adata.obsm["X_pca"], dtype=float)
    ratio = np.asarray(adata.uns["pca"]["variance_ratio"], dtype=float)
    cen = np.asarray(adata.layers["centered"], dtype=float)
    fit = PCA(n_components=stored.shape[1], svd_solver="full").fit(cen)
    assert np.allclose(fit.explained_variance_ratio_, ratio, atol=1e-6)
    assert abs(np.corrcoef(stored[:, 0], fit.transform(cen)[:, 0])[0, 1]) > 0.999
    X = np.asarray(adata.X, dtype=float)
    fx = PCA(n_components=stored.shape[1], svd_solver="full").fit(X)
    assert abs(np.corrcoef(stored[:, 0], fx.transform(X)[:, 0])[0, 1]) < 0.99


def test_observed_counts_and_the_workbook_maximum(cfg, adata, summary):
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for c in cfg["conditions"]:
        x = pd.to_numeric(summary[f"Observed_{c}"], errors="coerce").to_numpy()
        assert (x == obs[c].to_numpy()).all()
    for name in cfg["contrasts"]:
        a_, b_ = name.split("_vs_")
        oa, ob = obs[a_].to_numpy(), obs[b_].to_numpy()
        oc = pd.to_numeric(summary[f"Observed_{name}"], errors="coerce").to_numpy()
        assert (oc == np.maximum(oa, ob)).all(), "workbook column is the maximum"


def test_fully_imputed_contrasts_are_neutralised(cfg, adata):
    obs = pfx.observed_counts(adata, cfg["conditions"])
    q = np.asarray(adata.varm["q_ebayes"], dtype=float)
    lfc = np.asarray(adata.varm["log2fc"], dtype=float)
    for name, j in pfx.contrast_index(adata).items():
        a_, b_ = name.split("_vs_")
        both_empty = (obs[a_].to_numpy() == 0) & (obs[b_].to_numpy() == 0)
        if both_empty.any():
            assert np.allclose(q[both_empty, j], 1.0)
            assert np.allclose(lfc[both_empty, j], 0.0)


def test_statistics_present_and_not_pilot(adata):
    assert not bool(adata.uns["pilot_study_mode"])
    assert len(np.asarray(adata.uns["analysis"]["pilot_contrasts"])) == 0
    n = len(adata.uns["contrast_names"])
    for k in ("log2fc", "q_ebayes", "p_ebayes", "q_raw", "p_raw", "nrsc"):
        assert np.asarray(adata.varm[k]).shape == (adata.n_vars, n)


# --------------------------------------------------------------------------- #
# PRONE export
# --------------------------------------------------------------------------- #
def test_prone_tables_are_proteins_by_samples_and_preserve_raw(cfg, adata):
    """PRONE needs proteins x samples, linear, with genuine NA kept."""
    inten, md = pfx.prone_tables(adata, cfg)
    raw = pfx.matrices(adata)["raw"]
    assert inten.shape == (adata.n_vars, adata.n_obs + 3)
    assert list(md["Column"]) == list(inten.columns[3:])
    block = inten[md["Column"]].to_numpy(dtype=float)
    assert np.array_equal(np.isnan(block), np.isnan(raw.T)), "missingness altered"
    assert np.allclose(block, raw.T, equal_nan=True), "values altered"
    assert (block[np.isfinite(block)] > 0).all(), "PRONE logs the input; needs positives"


def test_prone_column_names_survive_r_make_names(cfg, adata):
    """read.csv() rewrites a header starting with a digit, md$Column is untouched."""
    _, md = pfx.prone_tables(adata, cfg)
    for c in md["Column"]:
        assert c[0].isalpha(), f"{c} would be rewritten by make.names()"
        assert all(ch.isalnum() or ch == "_" for ch in c), f"{c} is not R-safe"
    assert md["Column"].is_unique


def test_prone_metadata_has_exactly_the_requested_columns(cfg, adata):
    _, md = pfx.prone_tables(adata, cfg)
    assert list(md.columns) == ["Column", "Condition"]
    assert set(md["Condition"]) == set(cfg["conditions"])
    assert md.groupby("Condition").size().nunique() == 1, "unbalanced design"


def test_prone_annotation_columns_match_prone_defaults(cfg, adata):
    """load_data() defaults are protein_column='Protein.IDs', gene_column='Gene.Names'."""
    inten, _ = pfx.prone_tables(adata, cfg)
    assert list(inten.columns[:3]) == ["Protein.IDs", "Gene.Names", "Protein.Description"]
    assert inten["Protein.IDs"].is_unique
    assert (inten["Protein.IDs"].str.len() > 0).all()
    assert list(inten["Protein.IDs"]) == list(adata.var_names.astype(str))


def test_prone_export_uses_the_unnormalised_layer(cfg, adata):
    """It must be `raw`, not `normalized` and not the imputed `X`."""
    inten, md = pfx.prone_tables(adata, cfg)
    block = inten[md["Column"]].to_numpy(dtype=float)
    m = pfx.matrices(adata)
    assert np.allclose(block, m["raw"].T, equal_nan=True)
    # per-run medians still differ, i.e. no median equalisation has been applied
    with np.errstate(invalid="ignore"):
        med = np.nanmedian(np.log2(block), axis=0)
    assert np.ptp(med) > 1.0, "looks median-equalised; wrong layer exported"
