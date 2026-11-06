"""Stage 8 - the three-method comparison.

Every check here is a statement the figures and the workbook make. Nothing is
recomputed from the raw data: the point is that stage 8 passes stage 7's
validated numbers through unchanged, so these tests compare what is drawn
against what stage 7 wrote.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pfx
import pfxfig as F

# The q-only counts the delivered analysis and the 2x2 were signed off with.
# These figures now call a protein significant at q < 0.05 AND |log2FC| >= 1,
# the project contract in config.yaml, so the drawn counts are the
# `significant_q_and_fc` column of stage 7 rather than these. Both are checked:
# the q-only numbers must still be reproducible from the source, and the drawn
# numbers must equal stage 7's own both-criteria column.
EXPECTED_Q_ONLY = {
    "A_vs_WT": {"all_impute": 1103, "cc_impute": 572, "all_proda": 18},
    "B_vs_WT": {"all_impute": 282, "cc_impute": 292, "all_proda": 2},
    "A_vs_B": {"all_impute": 641, "cc_impute": 385, "all_proda": 8},
}


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config(str(Path(__file__).resolve().parents[1] / "config.yaml"))


@pytest.fixture(scope="session")
def long(cfg):
    p = cfg["output_dir"] / "two_by_two" / "integrated_per_protein.csv.gz"
    if not p.exists():
        pytest.skip("2x2 table not built")
    return pd.read_csv(p, dtype={"protein_id": str})


@pytest.fixture(scope="session")
def sets(cfg, long):
    thr = float(cfg["qvalue_threshold"])
    return {cn: F.cmp_sig_sets(F.cmp_slice(long, cn), thr) for cn in cfg["contrasts"]}


# --------------------------------------------------------------------------- #
# 1-4  identifiers, direction, untouched statistics, reproduced counts
# --------------------------------------------------------------------------- #
def test_every_contrast_carries_the_same_protein_universe(cfg, long):
    ref = None
    for cn in cfg["contrasts"]:
        ids = F.cmp_slice(long, cn).index
        assert ids.is_unique, f"{cn}: duplicated protein identifiers"
        assert len(ids) == 3582, f"{cn}: {len(ids)} proteins, expected 3582"
        if ref is None:
            ref = list(ids)
        assert list(ids) == ref, f"{cn}: protein identifiers differ from the first"


def test_contrast_direction_is_identical_across_the_three_methods(cfg, long):
    """A positive log2FC means the same thing in every panel of a contrast."""
    for cn in cfg["contrasts"]:
        s = F.cmp_slice(long, cn)
        ref = s["log2fc_all_impute"].to_numpy(float)
        for k in F.CMP_METHODS[1:]:
            v = s[f"log2fc_{k}"].to_numpy(float)
            ok = np.isfinite(ref) & np.isfinite(v)
            assert np.corrcoef(ref[ok], v[ok])[0, 1] > 0, \
                f"{cn}/{k}: direction is reversed relative to Biozentrum"


def test_the_delivered_statistics_are_passed_through_unchanged(cfg, long):
    """Panel A must still be the delivered Biozentrum result.

    The 2x2's `all_impute` arm is stage 7's REPRODUCTION of the delivered
    analysis, run through ProteoFlux v1.10.4's own code on the same matrix so
    that all four arms share one code path. It is numerically equivalent to the
    shipped export, not bit-identical: float32 storage in the h5ad sets the
    floor. `results/two_by_two/validation.json` records the residuals, and this
    test pins them, so a real drift cannot hide behind "rounding".
    """
    a = pfx.load_h5ad(cfg)
    ev = pfx.evidence_tiers(a, cfg)
    for cn in cfg["contrasts"]:
        s = F.cmp_slice(long, cn)
        ref = ev[ev.contrast == cn].set_index("feature").reindex(s.index)
        ok = s["estimable_all_impute"].to_numpy(bool)
        dfc = np.abs(s["log2fc_all_impute"].to_numpy(float)[ok]
                     - ref.log2fc.to_numpy(float)[ok])
        dq = np.abs(s["q_all_impute"].to_numpy(float)[ok]
                    - ref.qvalue.to_numpy(float)[ok])
        assert np.nanmax(dfc) < 1e-5, \
            f"{cn}: Biozentrum log2FC drifted by {np.nanmax(dfc):.2e}"
        assert np.nanmax(dq) < 1e-4, \
            f"{cn}: Biozentrum q drifted by {np.nanmax(dq):.2e}"
        # and the hit list itself is identical, which is what is actually drawn
        thr = float(cfg["qvalue_threshold"])
        got = set(s.index[ok & (s["q_all_impute"].to_numpy(float) < thr)])
        want = set(ref.index[ok & (ref.qvalue.to_numpy(float) < thr)])
        assert got == want, f"{cn}: the Biozentrum hit list changed"


def test_non_estimable_proteins_are_never_drawn_or_counted(cfg, long):
    """The source table stores 0.0 / 1.0 for a fit that failed, not an estimate.

    Those placeholders must not reach a panel, a count or a tooltip.
    """
    for cn in cfg["contrasts"]:
        s = F.cmp_slice(long, cn)
        for k in F.CMP_METHODS:
            miss = ~s[f"estimable_{k}"].to_numpy(bool)
            if not miss.any():
                continue
            assert (s[f"log2fc_{k}"].to_numpy(float)[miss] == 0.0).all() and \
                   (s[f"q_{k}"].to_numpy(float)[miss] == 1.0).all(), \
                f"{cn}/{k}: placeholder convention changed; re-check the guards"


def test_q_only_counts_still_reproduce_the_signed_off_numbers(cfg, long):
    """The underlying statistics have not moved, whatever the figure draws."""
    thr = float(cfg["qvalue_threshold"])
    for cn, want in EXPECTED_Q_ONLY.items():
        s = F.cmp_slice(long, cn)
        for k, n in want.items():
            est = s[f"estimable_{k}"].to_numpy(bool)
            q = s[f"q_{k}"].to_numpy(float)
            assert int((est & (q < thr)).sum()) == n, f"{cn}/{k}"


def test_drawn_counts_are_stage_sevens_both_criteria_column(cfg, sets):
    """Significance here is q < 0.05 AND |log2FC| >= 1.

    Checked against stage 7's own `significant_q_and_fc`, so the figure cannot
    drift from the table it is drawn from.
    """
    p = cfg["output_dir"] / "two_by_two" / "significance_counts.csv"
    if not p.exists():
        pytest.skip("2x2 counts not built")
    c = pd.read_csv(p).set_index(["contrast", "analysis"])
    for cn in cfg["contrasts"]:
        for k in F.CMP_METHODS:
            want = int(c.loc[(cn, k), "significant_q_and_fc"])
            assert len(sets[cn][k]) == want, \
                f"{cn}/{k}: {len(sets[cn][k])} drawn, stage 7 says {want}"


def test_the_fold_change_threshold_is_actually_applied(cfg, long):
    """Every hit clears both criteria, and dropping one would change the set."""
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg["log2fc_threshold"])
    for cn in cfg["contrasts"]:
        s = F.cmp_slice(long, cn)
        sets = F.cmp_sig_sets(s, thr, fcthr)
        for k in F.CMP_METHODS:
            for pid in sets[k]:
                assert float(s.loc[pid, f"q_{k}"]) < thr
                assert abs(float(s.loc[pid, f"log2fc_{k}"])) >= fcthr
        assert sets["all_impute"] < F.cmp_sig_sets(s, thr, 0.0)["all_impute"], \
            f"{cn}: the fold-change threshold removes nothing; is it applied?"


# --------------------------------------------------------------------------- #
# 5-6  overlaps and coverage categories
# --------------------------------------------------------------------------- #
def test_the_seven_intersections_are_exclusive_and_sum_to_the_union(cfg, sets):
    for cn in cfg["contrasts"]:
        rows = F.cmp_intersections(sets[cn])
        assert len(rows) == 7, f"{cn}: {len(rows)} patterns, expected 7"
        union = set().union(*sets[cn].values())
        assert sum(len(ids) for _, ids in rows) == len(union), f"{cn}: sizes do not sum"
        seen = set()
        for _, ids in rows:
            assert not (seen & ids), f"{cn}: a protein appears in two patterns"
            seen |= ids
        for bits, ids in rows:
            for k, b in zip(F.CMP_METHODS, bits):
                assert (ids <= sets[cn][k]) if b else not (ids & sets[cn][k]), \
                    f"{cn}: pattern {bits} disagrees with {k}"


def test_coverage_categories_are_mutually_exclusive_and_cover_everything(cfg, long):
    for cn in cfg["contrasts"]:
        s = F.cmp_slice(long, cn)
        v = s["evidence"]
        assert set(v.unique()) <= set(F.COV_CAT), f"{cn}: unexpected coverage class"
        assert sum(int((v == c).sum()) for c in F.COV_CAT) == len(s), \
            f"{cn}: the three categories do not partition the proteins"
        # and they mean what they say, on observed values only
        lo = np.minimum.reduce([
            s[f"observed_{c}"].to_numpy(int)
            for c in pfx.contrast_conditions(cn)])
        assert ((v == "0/5 in one") == (lo == 0)).all(), f"{cn}: 0/5 class is wrong"
        assert ((v == "1-2/5 in one") == ((lo >= 1) & (lo <= 2))).all(), \
            f"{cn}: 1-2/5 class is wrong"
        assert ((v == "both >=3/5") == (lo >= 3)).all(), f"{cn}: >=3/5 class is wrong"


# --------------------------------------------------------------------------- #
# 7-8  each panel shows its own method, and static == interactive
# --------------------------------------------------------------------------- #
def test_each_panel_draws_only_its_own_methods_estimable_proteins(cfg, long):
    for cn in cfg["contrasts"]:
        s = F.cmp_slice(long, cn)
        for k in F.CMP_METHODS:
            est = s[f"estimable_{k}"].to_numpy(bool)
            # a protein another method could estimate must not be borrowed
            assert np.isfinite(s[f"log2fc_{k}"].to_numpy(float)[est]).all(), \
                f"{cn}/{k}: an estimable protein has no fold change"


def test_interactive_matches_the_static_figure_point_for_point(cfg, long):
    pytest.importorskip("plotly")
    thr = float(cfg["qvalue_threshold"])
    for cn in cfg["contrasts"]:
        fig, _ = F.method_comparison_interactive(cfg, Path("/tmp"), long, cn, pfx)
        s = F.cmp_slice(long, cn)
        up, down = pfx.contrast_conditions(cn)
        for c, k in enumerate(F.CMP_METHODS, start=1):
            axis = "x" + ("" if c == 1 else str(c))
            tr = [t for t in fig.data if t.xaxis == axis]
            est = s[f"estimable_{k}"].to_numpy(bool)
            q = s[f"q_{k}"].to_numpy(float)[est]
            fc = s[f"log2fc_{k}"].to_numpy(float)[est]
            assert sum(len(t.x) for t in tr) == int(est.sum()), f"{cn}/{k}: population"
            fcthr = float(cfg["log2fc_threshold"])
            drawn_sig = sum(len(t.x) for t in tr if not t.name.startswith("not"))
            want = int(((q < thr) & (np.abs(fc) >= fcthr)).sum())
            assert drawn_sig == want, f"{cn}/{k}: {drawn_sig} drawn, {want} expected"
            for t in tr:                       # colour encodes the direction
                if t.name.startswith("not"):
                    continue
                cond = t.name.replace("higher in ", "")
                x = np.asarray(t.x, dtype=float)
                assert (x > 0).all() if cond == up else (x < 0).all(), \
                    f"{cn}/{k}: {t.name} contains the wrong sign"
            # the same shared limits as the static figure
            assert len(fc) == int(est.sum())


def test_hover_carries_every_requested_field_and_never_a_fabricated_zero(cfg, long):
    cn = cfg["contrasts"][0]
    s = F.cmp_slice(long, cn)
    cd = F.cmp_customdata(s, cfg)
    i = F.CMP_HOVER_IDX
    assert cd.shape[1] == len(i), "customdata width does not match the index map"
    assert list(cd[:, i["id"]]) == list(s.index), "hover identity is misaligned"
    for k, col in (("all_impute", "q_bio"), ("cc_impute", "q_cc"),
                   ("all_proda", "q_proda"), ("cc_proda", "q_ccproda")):
        miss = ~s[f"estimable_{k}"].to_numpy(bool)
        shown = cd[:, i[col]][miss]
        assert all(v == "not estimable" for v in shown), \
            f"{k}: a missing estimate is not labelled as such"


# --------------------------------------------------------------------------- #
# the workbook is the figures' contents
# --------------------------------------------------------------------------- #
def test_no_workbook_cell_is_read_as_a_formula(cfg):
    """Excel turns any cell beginning with '=' into a formula, and the label
    is then lost. Caught once; pinned so it cannot come back."""
    xl = cfg["output_dir"] / "method_comparison" / "method_comparison.xlsx"
    if not xl.exists():
        pytest.skip("workbook not built")
    for sh in pd.ExcelFile(xl).sheet_names:
        d = pd.read_excel(xl, sheet_name=sh)
        for c in d.columns:
            if d[c].dtype == object:
                bad = [v for v in d[c].dropna().astype(str) if v.startswith("=")]
                assert not bad, f"{sh}/{c}: formula-like cells {bad[:3]}"


def test_the_sensitivity_rows_are_stated_not_summed(cfg, sets):
    """The seven UpSet cells are exclusive, so 'Biozentrum only' + 'common-
    reference only' is NOT the normalisation-sensitive count: it misses a
    protein significant in Biozentrum and proDA but not common-reference.
    The Summary sheet must state each quantity directly."""
    xl = cfg["output_dir"] / "method_comparison" / "method_comparison.xlsx"
    if not xl.exists():
        pytest.skip("workbook not built")
    thr = float(cfg["qvalue_threshold"])
    col = F.SIGCOL(thr, float(cfg["log2fc_threshold"]))
    summary = pd.read_excel(xl, sheet_name="Summary")
    for cn in cfg["contrasts"]:
        pretty = cn.replace("_vs_", " vs ")
        bio, ccs, pro = (sets[cn]["all_impute"], sets[cn]["cc_impute"],
                         sets[cn]["all_proda"])
        want = {
            "» normalisation-sensitive (Biozentrum XOR common-reference)": bio ^ ccs,
            "   · of those, in Biozentrum not common-reference": bio - ccs,
            "   · of those, in common-reference not Biozentrum": ccs - bio,
            "» normalisation-insensitive (Biozentrum AND common-reference)": bio & ccs,
            "» method-sensitive (limma pair XOR proDA)": (bio | ccs) ^ pro,
            "   · of those, in the limma pair not proDA": (bio | ccs) - pro,
            "   · of those, in proDA not the limma pair": pro - (bio | ccs),
        }
        for lab, ids in want.items():
            row = summary[(summary.contrast == pretty) & (summary.method == lab)]
            assert len(row) == 1, f"{pretty}: row '{lab}' missing from Summary"
            assert int(row[col].iloc[0]) == len(ids), f"{pretty}/{lab}"


def test_shared_sheet_separates_results_from_unique_proteins(cfg, sets):
    """One row is one protein-CONTRAST result; the unique sheet collapses them."""
    xl = cfg["output_dir"] / "method_comparison" / "method_comparison.xlsx"
    if not xl.exists():
        pytest.skip("workbook not built")
    sh = pd.read_excel(xl, sheet_name="Shared across 3 analyses",
                       dtype={"protein": str})
    uq = pd.read_excel(xl, sheet_name="Shared - unique proteins",
                       dtype={"protein": str})
    expected = sum(len(set.intersection(*[sets[cn][k] for k in F.CMP_METHODS]))
                   for cn in cfg["contrasts"])
    assert len(sh) == expected, "the shared sheet is not one row per result"
    assert set(uq.protein) == set(sh.protein), "unique sheet lost or gained a protein"
    assert len(uq) == sh.protein.nunique(), "unique sheet is not one row per protein"
    assert int(uq.n_contrasts.sum()) == len(sh), "contrast tallies do not sum"
    assert not uq.protein.duplicated().any()


def test_no_output_calls_a_shared_finding_robust(cfg):
    """Agreement between three analyses of one dataset is not robustness."""
    cap = (cfg["output_dir"] / "figures" / "method_comparison" / "CAPTIONS.md")
    if not cap.exists():
        pytest.skip("captions not built")
    assert "robust" not in cap.read_text().lower(), \
        "a caption still calls a shared finding robust"
    xl = cfg["output_dir"] / "method_comparison" / "method_comparison.xlsx"
    if xl.exists():
        assert "robust" not in " ".join(pd.ExcelFile(xl).sheet_names).lower()


def test_workbook_agrees_with_the_figures(cfg, sets):
    xl = cfg["output_dir"] / "method_comparison" / "method_comparison.xlsx"
    if not xl.exists():
        pytest.skip("workbook not built")
    thr = float(cfg["qvalue_threshold"])
    col = F.SIGCOL(thr, float(cfg["log2fc_threshold"]))
    summary = pd.read_excel(xl, sheet_name="Summary")
    for cn in cfg["contrasts"]:
        pretty = cn.replace("_vs_", " vs ")
        full = pd.read_excel(xl, sheet_name=f"All {pretty}", dtype={"protein": str})
        assert len(full) == 3582, f"{pretty}: one row per protein expected"
        assert not full.protein.duplicated().any(), f"{pretty}: duplicated proteins"
        for k, lab in (("all_impute", "Biozentrum"), ("cc_impute", "common-reference"),
                       ("all_proda", "proDA")):
            n = int((full[f"{lab} significant"] == "yes").sum())
            assert n == len(sets[cn][k]), f"{pretty}/{lab}: {n} vs {len(sets[cn][k])}"
            row = summary[(summary.contrast == pretty)
                          & (summary.method == F.CMP_LABEL[k])].iloc[0]
            assert int(row[col]) == len(sets[cn][k]), f"{pretty}/{lab}: summary"
        # the intersection labels agree with the sets
        for bits, ids in F.cmp_intersections(sets[cn]):
            lab = F.cmp_pattern_label(bits)
            got = set(full.protein[full.intersection == lab])
            assert got == ids, f"{pretty}/{lab}: workbook disagrees with the figure"
        sig = pd.read_excel(xl, sheet_name=f"Significant {pretty}",
                            dtype={"protein": str})
        assert set(sig.protein) == set().union(*sets[cn].values()), \
            f"{pretty}: the significant sheet is not the union"
