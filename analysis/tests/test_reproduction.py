"""The reproducibility control must keep reproducing the delivered analysis.

These tests read `results/reproduction/`, which `repro_biozentrum.py` writes.
They are skipped when that stage has not been run (it needs an interpreter that
can import proteoflux v1.10.4 and inmoose).

Tolerances are the float32 storage precision of the delivered matrices, not
free parameters: `X` and every `layers/*` in the h5ad are float32 on disk.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pfx

# float32 has ~7 significant digits; a log2 intensity near 20 is spaced ~2e-6.
TOL_LOG2FC = 1e-5
TOL_PQ = 1e-4
EXPECTED_SIGNIFICANT = {"A_vs_WT": 1103, "B_vs_WT": 282, "A_vs_B": 641}


@pytest.fixture(scope="module")
def repro_dir():
    cfg = pfx.load_config()
    d = cfg["output_dir"] / "reproduction"
    if not (d / "significance_summary.csv").exists():
        pytest.skip("reproduction stage not run (needs proteoflux + inmoose)")
    return d


def test_every_protein_and_contrast_is_compared(repro_dir, ):
    t = pd.read_csv(repro_dir / "comparison_per_protein.csv.gz")
    assert len(t) == 3582 * 3, "one row per protein per contrast"
    assert t["protein_id"].nunique() == 3582
    assert set(t["contrast"]) == {"A_vs_B", "A_vs_WT", "B_vs_WT"}
    assert t.groupby("contrast")["protein_id"].nunique().eq(3582).all()


def test_no_protein_is_missing_or_extra(repro_dir):
    p = json.loads((repro_dir / "reproduction_provenance.json").read_text())
    i = p["identifiers"]
    assert i["id_sets_identical"] is True
    assert i["missing_from_reproduction"] == []
    assert i["extra_in_reproduction"] == []
    assert i["n_shipped"] == i["n_reproduced"] == 3582


def test_design_sample_order_and_contrasts_match(repro_dir):
    d = json.loads((repro_dir / "reproduction_provenance.json").read_text())["design"]
    assert d["sample_names_identical_and_ordered"] is True
    assert d["conditions_identical"] is True
    assert d["contrast_names_identical_and_ordered"] is True
    assert d["design_formula_reproduced"] == d["design_formula_shipped"]
    assert d["df_residual_reproduced"] == d["df_residual_shipped"] == 12
    assert d["n_fully_imputed_reproduced"] == d["n_fully_imputed_shipped"]
    assert d["replicates_per_condition"] == {"WT": 5, "A": 5, "B": 5}


def test_statistics_agree_within_float32_precision(repro_dir):
    t = pd.read_csv(repro_dir / "statistic_discrepancies.csv")
    worst = t.set_index(["statistic", "contrast"])["max_abs_diff"]
    for stat, tol in [("log2fc", TOL_LOG2FC), ("p_ebayes", TOL_PQ),
                      ("q_ebayes", TOL_PQ), ("p_raw", TOL_PQ), ("q_raw", TOL_PQ)]:
        got = worst.loc[stat].max()
        assert got < tol, f"{stat}: max|diff| {got:.3e} exceeds {tol:.0e}"


def test_normalisation_offsets_agree(repro_dir):
    t = pd.read_csv(repro_dir / "normalisation_offsets.csv")
    assert len(t) == 15
    assert t["abs_diff"].max() < TOL_LOG2FC


def test_imputed_cells_agree_which_is_what_pins_the_seed(repro_dir):
    """lc_conmed draws from rng.normal(); the seed is NOT recorded in the export.
    Agreement on the imputed cells is the only evidence the draw sequence matched."""
    t = pd.read_csv(repro_dir / "matrix_discrepancies.csv").set_index("matrix")
    row = t.loc["X: imputed cells"]
    assert row["cells_compared"] == 7117
    assert row["max_abs_diff"] < TOL_LOG2FC


def test_significant_identities_agree_not_merely_counts(repro_dir):
    t = pd.read_csv(repro_dir / "significance_summary.csv")
    assert len(t) == 3
    for _, r in t.iterrows():
        assert r["n_sig_shipped"] == EXPECTED_SIGNIFICANT[r["contrast"]]
        assert r["n_sig_reproduced"] == EXPECTED_SIGNIFICANT[r["contrast"]]
        assert bool(r["identical_id_sets"]) is True
        assert r["lost_vs_shipped"] == 0 and r["gained_vs_shipped"] == 0
        assert r["jaccard"] == 1.0
    assert pd.read_csv(repro_dir / "significance_discrepancies.csv").empty


def test_reproduction_is_not_claimed_to_be_bit_for_bit(repro_dir):
    """The delivered matrices are float32, so exact reproduction is impossible.
    This guards the report's wording as much as the result."""
    t = pd.read_csv(repro_dir / "bitwise_agreement.csv").set_index("array")
    assert t.loc["X (analysis matrix)", "n_bitwise_identical"] == 0
    # the only bitwise-identical statistic cells are the neutralised ones
    assert t.loc["log2fc", "n_bitwise_identical"] < t.loc["log2fc", "n_compared"]


def test_seed_42_is_the_only_seed_that_reproduces(repro_dir):
    t = pd.read_csv(repro_dir / "seed_identifiability.csv").set_index("seed")
    assert t.loc[42, "max_abs_diff_imputed_cells"] < TOL_LOG2FC
    others = t.drop(index=42)
    assert (others["max_abs_diff_imputed_cells"] > 0.1).all(), \
        "a wrong seed must visibly degrade agreement, or the test proves nothing"


def test_counts_alone_would_not_have_proven_reproduction(repro_dir):
    """Wrong seeds still land within ~1% of the original counts. Documented so the
    report's 'counts are not sufficient evidence' claim stays checkable."""
    t = pd.read_csv(repro_dir / "seed_identifiability.csv")
    wrong = t[t["seed"] != 42]
    near = (wrong["n_sig_A_vs_WT"] - EXPECTED_SIGNIFICANT["A_vs_WT"]).abs() < 11
    assert near.any(), "expected at least one wrong seed to nearly match the count"


def test_reproduction_agrees_with_the_delivered_workbook_too(repro_dir):
    t = pd.read_csv(repro_dir / "workbook_comparison.csv")
    assert len(t) == 9, "log2FC/QVALUE/PVALUE x 3 contrasts"
    assert (t["n_compared"] == 3582).all()
    assert t["max_abs_diff"].max() < TOL_PQ


def test_export_is_in_the_original_proteoflux_format(repro_dir):
    t = pd.read_csv(repro_dir / "reproduced_summary_proteoflux_format.csv.gz",
                    nrows=5)
    for c in ("UNIPROT_AC", "log2FC_A_vs_WT", "QVALUE_A_vs_WT", "PVALUE_A_vs_WT",
              "Processed_log2_Intensities001_NS001_B26"):
        assert c in t.columns, f"missing original-format column {c}"


def test_the_earlier_reproduction_claim_still_holds(repro_dir):
    """Report 06 claimed max|dlog2FC| ~ 2.1e-6, max|dq| ~ 1.5e-5 and exact counts
    from pf_refit's control_full. That path is re-run by repro_biozentrum.py."""
    f = repro_dir / "prior_claim_verification.json"
    if not f.exists():
        pytest.skip("pf_refit.py was not importable when the stage ran")
    p = json.loads(f.read_text())
    assert p["counts_identical"] is True
    assert all(p["identical_significant_id_sets"].values())
    assert p["df_residual"] == 12
    # the claimed magnitudes, to one significant figure
    assert 2.0e-6 <= p["max_abs_diff_log2fc"] < 2.2e-6
    assert 1.4e-5 <= p["max_abs_diff_q_ebayes"] < 1.6e-5


def test_starting_from_raw_is_at_least_as_tight_as_starting_from_lognorm(repro_dir):
    f = repro_dir / "prior_claim_verification.json"
    if not f.exists():
        pytest.skip("pf_refit.py was not importable when the stage ran")
    prior = json.loads(f.read_text())
    st = pd.read_csv(repro_dir / "statistic_discrepancies.csv")
    mine = st.set_index("statistic").loc["log2fc", "max_abs_diff"].max()
    assert mine <= prior["max_abs_diff_log2fc"], \
        "reproducing from layers['raw'] should not be worse than from lognorm"


def test_settings_table_is_generated_and_flags_what_was_assumed(repro_dir):
    """The settings table must keep separating recorded values from assumed ones;
    collapsing that distinction is the failure mode it exists to prevent."""
    f = repro_dir / "ANALYSIS_SETTINGS.md"
    assert f.exists()
    t = f.read_text()
    for recorded in ("`limma_ebayes`", "`0 + A + B + WT`", "| Residual df | 12",
                     "A_vs_B, A_vs_WT, B_vs_WT"):
        assert recorded in t, f"missing recorded setting: {recorded}"
    # the seed and the five lc_conmed shape parameters must stay labelled
    assert t.count("**assumed, confirmed post hoc**") >= 5
    assert "`random_state` | 42 | **assumed, confirmed post hoc**" in t
    # q<0.05 is ours, not ProteoFlux's
    assert "**our choice**" in t
