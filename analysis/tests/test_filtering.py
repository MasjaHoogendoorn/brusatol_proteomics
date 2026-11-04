"""Filter matching, observation counts, normalisation offsets, sample alignment."""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pfx

warnings.simplefilter("ignore", RuntimeWarning)
STRATEGIES = ["original", "coverage", "biology", "combined"]


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config()


@pytest.fixture(scope="session")
def adata(cfg):
    return pfx.load_h5ad(cfg)


@pytest.fixture(scope="session")
def matches(cfg, adata):
    return pfx.biological_exclusions(adata, cfg)


def _need(p: Path):
    if not p.exists():
        pytest.skip(f"{p.name} not built; run 04_filtering.py")
    return p


# --------------------------------------------------------------------------- #
# coverage filter
# --------------------------------------------------------------------------- #
def test_coverage_filter_uses_observed_values_in_every_condition(cfg, adata):
    k = int(cfg["filtering"]["min_observed_per_condition"])
    mask = pfx.coverage_mask_per_condition(adata, cfg)
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for c in cfg["conditions"]:
        assert (obs[c].to_numpy()[mask] >= k).all(), f"{c} below {k} inside the kept set"
    assert (obs[cfg["conditions"]].min(axis=1).to_numpy() < k)[~mask].all()
    # and it is derived from raw, never from the imputed matrix
    raw = np.asarray(adata.layers["raw"], dtype=float)
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for c in cfg["conditions"]:
        assert (np.isfinite(raw[cond == c]).sum(axis=0) == obs[c].to_numpy()).all()


def test_coverage_filter_is_one_mask_for_all_contrasts(cfg, adata):
    """The analysed population must not change between contrasts."""
    mask = pfx.coverage_mask_per_condition(adata, cfg)
    assert mask.dtype == bool and mask.shape == (adata.n_vars,)


# --------------------------------------------------------------------------- #
# biological exclusions
# --------------------------------------------------------------------------- #
def test_every_match_is_a_real_substring_of_its_protein_description(cfg, adata, matches):
    """Guards against a mis-specified or over-broad pattern."""
    field = cfg["filtering"]["biological_match_field"]
    desc = adata.var[field].astype(str)
    ids = pd.Index(adata.var_names.astype(str))
    for _, r in matches.sample(min(120, len(matches)), random_state=0).iterrows():
        full = desc.iloc[ids.get_loc(r.protein_id)].lower()
        pats = [p.strip().lower() for p in r.rule.split(";")]
        if r.rule_kind == "keyword":
            import re as _re
            pats = [_re.search(r'word "([^"]+)"', r.rule).group(1).lower()]
        assert any(p in full for p in pats), f"{r.protein_id} does not contain {pats}"


def test_biological_matches_cover_every_worksheet_rule(cfg, adata, matches):
    pi = pd.read_excel(cfg["inputs"]["pi_exclusions"], header=0).dropna(subset=["Name"])
    assert set(matches["rule"]) <= set(pi["Name"].astype(str))
    # only the inner-membrane-complex rule is expected to fall short
    got = matches.groupby("rule").protein_id.nunique()
    short = [r for r in pi["Name"].astype(str)
             if got.get(r, 0) < int(pi.loc[pi["Name"] == r, "Number of times appearing"].iloc[0])]
    assert short == ['All proteins with the word "inner membrane complex" in their names'], short


def test_biological_mask_is_the_complement_of_the_match_set(cfg, adata, matches):
    keep = pfx.biological_mask(adata, cfg, matches)
    ids = np.array(adata.var_names.astype(str))
    assert set(ids[~keep]) == set(matches["protein_id"])
    assert keep.sum() + matches.protein_id.nunique() == adata.n_vars


def test_filter_sets_are_nested_as_expected(cfg, adata, matches):
    s = pfx.filter_sets(adata, cfg, matches)
    assert set(s) == set(STRATEGIES)
    assert s["original"].all()
    assert (s["combined"] == (s["coverage"] & s["biology"])).all()
    for k in STRATEGIES:
        assert (s[k] <= s["original"]).all()


# --------------------------------------------------------------------------- #
# normalisation offsets
# --------------------------------------------------------------------------- #
def test_offsets_reproduce_the_shipped_proteoflux_normalisation(cfg, adata):
    """Offsets on the full protein set must match what ProteoFlux actually applied."""
    m = pfx.matrices(adata)
    applied = np.nanmedian(m["normalized"] - m["lognorm"], axis=1)   # per-sample constant
    mine = pfx.median_normalisation_offsets(adata, None)
    # both are defined up to one common constant
    d = (applied - applied.mean()) - (mine - mine.mean())
    assert np.abs(d).max() < 1e-5, f"max deviation {np.abs(d).max():.2e}"


def test_offsets_are_centred_and_sample_aligned(cfg, adata):
    for sub in (None, pfx.coverage_mask_per_condition(adata, cfg)):
        off = pfx.median_normalisation_offsets(adata, sub)
        assert off.shape == (adata.n_obs,)
        assert abs(off.mean()) < 1e-9, "offsets must be centred"


def test_offsets_use_observed_cells_only(cfg, adata):
    """Imputed values must not enter the normalisation estimate."""
    m = pfx.matrices(adata)
    assert np.isnan(m["lognorm"]).sum() == np.isnan(m["raw"]).sum()
    off = pfx.median_normalisation_offsets(adata, None)
    manual = np.nanmedian(m["lognorm"], axis=1)
    assert np.allclose(off, manual.mean() - manual)


def test_proteoflux_normalisation_is_a_pure_per_sample_shift(adata):
    """The premise of the whole analysis: an offset change moves every protein in a
    sample by the same amount, so a fold-change shift is predictable."""
    m = pfx.matrices(adata)
    d = m["normalized"] - m["lognorm"]
    rng = np.nanmax(d, axis=1) - np.nanmin(d, axis=1)
    assert rng.max() < 1e-4, f"shift is not constant within a sample: {rng.max():.2e}"


# --------------------------------------------------------------------------- #
# stage 4 outputs
# --------------------------------------------------------------------------- #
def test_offsets_table_matches_a_fresh_computation(cfg, adata):
    t = pd.read_csv(_need(cfg["output_dir"] / "filtering" / "normalisation_offsets.csv"),
                    dtype={"sample": str})
    names = [s.split("_")[0] for s in adata.obs_names.astype(str)]
    assert list(t["sample"]) == names, "sample order drifted"
    assert list(t["condition"]) == list(adata.obs["CONDITION"].astype(str))
    masks = pfx.filter_sets(adata, cfg)
    for s in STRATEGIES:
        assert np.allclose(t[f"offset_{s}"].to_numpy(),
                           pfx.median_normalisation_offsets(adata, masks[s]), atol=1e-9)
        assert (t[f"n_proteins_{s}"] == int(masks[s].sum())).all()


def test_differential_table_universes_match_the_masks(cfg, adata):
    de = pd.read_csv(_need(cfg["output_dir"] / "filtering" / "differential_by_strategy.csv"))
    masks = pfx.filter_sets(adata, cfg)
    for s in STRATEGIES:
        assert (de[de.strategy == s].testing_universe == int(masks[s].sum())).all()
    orig = de[de.strategy == "original"]
    assert (orig.significant_original_q == orig.significant_recomputed_bh).all(), \
        "BH on the full universe must reproduce the shipped q-values"


def test_asymmetric_detection_rows_are_what_they_claim(cfg, adata):
    f = _need(cfg["output_dir"] / "filtering" / "asymmetric_detection.csv")
    t = pd.read_csv(f, dtype={"protein_id": str})
    if t.empty:
        pytest.skip("no asymmetric proteins")
    for _, r in t.iterrows():
        c = r["pattern"].split()[0]
        others = [o for o in cfg["conditions"] if o != c]
        assert all(r[f"observed_{o}"] == 5 for o in others), r["protein_id"]
        assert r[f"observed_{c}"] in (0, 1), r["protein_id"]
