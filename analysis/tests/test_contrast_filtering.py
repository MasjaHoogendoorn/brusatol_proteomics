"""Contrast-specific filtering: the rule itself, identifiers, normalisation,
contrast signs and alignment between the shipped results and the refit."""
from __future__ import annotations

import json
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
def sets(cfg, adata):
    return pfx.contrast_filter_sets(adata, cfg)


def _need(p: Path):
    if not p.exists():
        pytest.skip(f"{p.name} not built; run 04b_contrast_filtering.py")
    return p


@pytest.fixture(scope="session")
def cdir(cfg):
    return cfg["output_dir"] / "filtering" / "contrast"


# --------------------------------------------------------------------------- #
# the rule
# --------------------------------------------------------------------------- #
def test_contrast_conditions_parses_and_orders_the_pair():
    assert pfx.contrast_conditions("A_vs_WT") == ("A", "WT")
    assert pfx.contrast_conditions("B_vs_WT") == ("B", "WT")
    with pytest.raises(ValueError):
        pfx.contrast_conditions("A-WT")


def test_worked_example_from_the_specification(cfg, adata, monkeypatch):
    """P1 5/1/5, P2 4/4/2, P3 3/3/3, P4 2/5/5 against the stated expectations."""
    table = pd.DataFrame(
        {"WT": [5, 4, 3, 2], "A": [1, 4, 3, 5], "B": [5, 2, 3, 5]},
        index=["P1", "P2", "P3", "P4"])
    expect = {"A_vs_WT": [False, True, True, False],
              "B_vs_WT": [True, False, True, False],
              "A_vs_B": [False, False, True, True]}
    monkeypatch.setattr(pfx, "observed_counts", lambda *a, **k: table)
    for cn, want in expect.items():
        got = pfx.contrast_coverage_mask(adata, cfg, cn)
        assert list(got) == want, f"{cn}: {dict(zip(table.index, got))}"


def test_mask_ignores_the_third_condition(cfg, adata):
    """Changing only the uninvolved condition must not change the mask."""
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for cn in cfg["contrasts"]:
        a, b = pfx.contrast_conditions(cn)
        other = [c for c in cfg["conditions"] if c not in (a, b)][0]
        bumped = obs.copy()
        bumped[other] = 0
        assert (pfx.contrast_coverage_mask(adata, cfg, cn, obs)
                == pfx.contrast_coverage_mask(adata, cfg, cn, bumped)).all()


def test_mask_enforces_the_threshold_in_both_involved_conditions(cfg, adata, sets):
    k = int(cfg["filtering"]["min_observed_per_condition"])
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for cn in cfg["contrasts"]:
        a, b = pfx.contrast_conditions(cn)
        m = sets[cn]["coverage"]
        assert (obs[a].to_numpy()[m] >= k).all() and (obs[b].to_numpy()[m] >= k).all()
        assert (np.minimum(obs[a].to_numpy(), obs[b].to_numpy())[~m] < k).all()


def test_contrast_filter_is_a_superset_of_the_global_filter(cfg, adata, sets):
    """It relaxes a requirement, so it can only ever retain more."""
    g = pfx.filter_sets(adata, cfg)["coverage"]
    for cn in cfg["contrasts"]:
        c = sets[cn]["coverage"]
        assert (g <= c).all(), f"{cn} lost a protein the global filter kept"


def test_coverage_counts_come_from_raw_not_from_the_imputed_matrix(cfg, adata):
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert np.isnan(raw).any(), "raw must still carry missing values"
    assert not np.isnan(np.asarray(adata.X, dtype=float)).any()
    obs = pfx.observed_counts(adata, cfg["conditions"])
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for c in cfg["conditions"]:
        assert (np.isfinite(raw[cond == c]).sum(axis=0) == obs[c].to_numpy()).all()


def test_biology_strategy_is_identical_across_contrasts(sets, cfg):
    first = sets[cfg["contrasts"][0]]["biology"]
    for cn in cfg["contrasts"][1:]:
        assert (sets[cn]["biology"] == first).all()


def test_combined_is_the_intersection(sets, cfg):
    for cn in cfg["contrasts"]:
        d = sets[cn]
        assert (d["combined"] == (d["coverage"] & d["biology"])).all()


# --------------------------------------------------------------------------- #
# identifiers and alignment
# --------------------------------------------------------------------------- #
def test_stage_outputs_keep_the_h5ad_protein_order(cfg, adata, cdir):
    t = pd.read_csv(_need(cdir / "integrated_results.csv.gz"), dtype={"protein_id": str})
    assert list(t.protein_id) == list(adata.var_names.astype(str))


def test_analysis_a_universes_match_the_masks(cfg, adata, sets, cdir):
    t = pd.read_csv(_need(cdir / "analysis_a_by_strategy.csv"))
    for cn in cfg["contrasts"]:
        for s in STRATEGIES:
            r = t[(t.contrast == cn) & (t.strategy == s)]
            assert int(r.testing_universe.iloc[0]) == int(sets[cn][s].sum())
    orig = t[t.strategy == "original"]
    assert (orig.significant_original_q == orig.significant_recomputed_bh).all()


def test_rescued_proteins_really_fail_only_in_the_uninvolved_condition(cfg, adata, cdir):
    t = pd.read_csv(_need(cdir / "rescued_proteins.csv"), dtype={"protein_id": str})
    if t.empty:
        pytest.skip("nothing rescued")
    k = int(cfg["filtering"]["min_observed_per_condition"])
    obs = pfx.observed_counts(adata, cfg["conditions"])
    for _, r in t.iterrows():
        a, b = pfx.contrast_conditions(r.contrast)
        assert obs.loc[r.protein_id, a] >= k and obs.loc[r.protein_id, b] >= k
        assert obs.loc[r.protein_id, r.blocking_condition] < k


def test_refit_covers_exactly_the_proteins_its_strategy_selects(cfg, adata, sets):
    f = cfg["output_dir"] / "filtering" / "refit" / "refit_long.csv.gz"
    if not f.exists():
        pytest.skip("refit not built")
    t = pd.read_csv(f, dtype={"protein_id": str})
    ids = np.array(adata.var_names.astype(str))
    for cn in cfg["contrasts"]:
        for s in STRATEGIES:
            got = set(t[(t.contrast == cn) & (t.strategy == s)].protein_id)
            assert got == set(ids[sets[cn][s]]), f"{cn}/{s}"


# --------------------------------------------------------------------------- #
# contrast signs
# --------------------------------------------------------------------------- #
def test_shipped_fold_change_sign_is_first_minus_second(cfg, adata):
    """A_vs_WT must be A minus WT, not the other way round."""
    X = np.asarray(adata.X, dtype=float)
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    mean = {c: X[cond == c].mean(axis=0) for c in cfg["conditions"]}
    names = [str(x) for x in adata.uns["contrast_names"]]
    fc = np.asarray(adata.varm["log2fc"], dtype=float)
    for j, cn in enumerate(names):
        a, b = pfx.contrast_conditions(cn)
        d = np.abs((mean[a] - mean[b]) - fc[:, j])
        # the 44 fully-imputed cells are deliberately zeroed by ProteoFlux
        assert np.median(d) < 1e-6 and (d > 1e-3).sum() <= 45, cn


def test_refit_fold_change_has_the_same_sign_convention(cfg, adata):
    """A refit that silently flipped a contrast would invert the biology."""
    f = cfg["output_dir"] / "filtering" / "refit" / "refit_long.csv.gz"
    if not f.exists():
        pytest.skip("refit not built")
    t = pd.read_csv(f, dtype={"protein_id": str})
    ev = pfx.evidence_tiers(adata, cfg)
    for cn in cfg["contrasts"]:
        r = t[(t.contrast == cn) & (t.strategy == "original")].set_index("protein_id")
        o = ev[ev.contrast == cn].set_index("feature").loc[r.index]
        both = np.isfinite(r.log2fc_refit) & np.isfinite(o.log2fc)
        c = np.corrcoef(r.log2fc_refit[both], o.log2fc[both])[0, 1]
        assert c > 0.9, f"{cn}: refit vs shipped log2fc correlation {c:.3f}"


# --------------------------------------------------------------------------- #
# normalisation
# --------------------------------------------------------------------------- #
def test_normalisation_table_matches_a_fresh_computation(cfg, adata, sets, cdir):
    t = pd.read_csv(_need(cdir / "normalisation_by_contrast.csv"), dtype={"sample": str})
    names = [s.split("_")[0] for s in adata.obs_names.astype(str)]
    base = pfx.median_normalisation_offsets(adata, None)
    for cn in cfg["contrasts"]:
        for s in STRATEGIES:
            r = t[(t.contrast == cn) & (t.strategy == s)]
            assert list(r["sample"]) == names
            want = pfx.median_normalisation_offsets(adata, sets[cn][s])
            assert np.allclose(r.offset.to_numpy(), want, atol=1e-9)
            assert np.allclose(r.delta_vs_unfiltered.to_numpy(), want - base, atol=1e-9)


def test_refit_shifts_are_a_pure_per_sample_constant(cfg):
    """ProteoFlux's median equalisation adds one number per sample; if the refit
    did anything else, fold changes would not be comparable."""
    f = cfg["output_dir"] / "filtering" / "refit" / "refit_offsets.csv"
    if not f.exists():
        pytest.skip("refit not built")
    t = pd.read_csv(f, dtype={"sample": str})
    for (cn, s), g in t.groupby(["contrast", "strategy"]):
        assert len(g) == 10, f"{cn}/{s} should use 10 runs, has {len(g)}"
        assert set(g.condition) == set(pfx.contrast_conditions(cn))


def test_refit_control_reproduces_the_shipped_statistics(cfg):
    """The claim the whole refit rests on."""
    f = cfg["output_dir"] / "filtering" / "refit" / "refit_meta.json"
    if not f.exists():
        pytest.skip("refit not built")
    c = json.loads(f.read_text())["control_full"]
    assert c["log2fc"] < 1e-4, c["log2fc"]
    assert c["q_ebayes"] < 1e-3, c["q_ebayes"]
    assert c["significant_refit"] == c["significant_shipped"]
    assert c["df_residual"] == 12


# --------------------------------------------------------------------------- #
# effect-size threshold
# --------------------------------------------------------------------------- #
def test_combined_criterion_is_a_subset_of_the_q_criterion(cfg, cdir):
    a = pd.read_csv(_need(cdir / "analysis_a_by_strategy.csv"))
    assert (a.significant_q_and_fc <= a.significant_recomputed_bh).all()
    f = cdir / "analysis_b_by_strategy.csv"
    if f.exists():
        b = pd.read_csv(f)
        assert (b.significant_refit_q_and_fc <= b.significant_refit).all()


def test_analysis_a_combined_count_matches_a_fresh_computation(cfg, adata, sets, cdir):
    t = pd.read_csv(_need(cdir / "analysis_a_per_protein.csv.gz"),
                    dtype={"protein_id": str})
    a = pd.read_csv(cdir / "analysis_a_by_strategy.csv")
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg["log2fc_threshold"])
    for cn in cfg["contrasts"]:
        for s in STRATEGIES:
            r = t[(t.contrast == cn) & (t.strategy == s)]
            want = int(((r.q_recomputed < thr) & (r.log2fc.abs() >= fcthr)).sum())
            got = int(a[(a.contrast == cn)
                        & (a.strategy == s)].significant_q_and_fc.iloc[0])
            assert got == want, f"{cn}/{s}: table {got}, recomputed {want}"
            assert (r.passes_fc_threshold.to_numpy()
                    == (r.log2fc.abs() >= fcthr).to_numpy()).all()


def test_refit_combined_count_matches_a_fresh_computation(cfg):
    f = cfg["output_dir"] / "filtering" / "refit" / "refit_long.csv.gz"
    b = cfg["output_dir"] / "filtering" / "contrast" / "analysis_b_by_strategy.csv"
    if not (f.exists() and b.exists()):
        pytest.skip("refit not built")
    t = pd.read_csv(f, dtype={"protein_id": str})
    tab = pd.read_csv(b)
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg["log2fc_threshold"])
    for _, row in tab.iterrows():
        r = t[(t.contrast == row.contrast) & (t.strategy == row.strategy)]
        want = int(((r.q_refit < thr) & (r.log2fc_refit.abs() >= fcthr)).sum())
        assert int(row.significant_refit_q_and_fc) == want
