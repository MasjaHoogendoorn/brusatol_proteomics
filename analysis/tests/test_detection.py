"""Stage 9 - the detection heatmap.

The heatmap makes one claim: every protein group in the universe is placed in
exactly one cell, by how many replicates actually carried a quantified
measurement. These tests check that claim against the source matrix, and check
that nothing imputed, zero-filled or recomputed leaks into it.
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


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config(str(Path(__file__).resolve().parents[1] / "config.yaml"))


@pytest.fixture(scope="session")
def adata(cfg):
    return pfx.load_h5ad(cfg)


@pytest.fixture(scope="session")
def cells(cfg, adata):
    return {cn: F.detection_cells(adata, cfg, cn, pfx) for cn in cfg["contrasts"]}


# --------------------------------------------------------------------------- #
# the source semantics the whole figure rests on
# --------------------------------------------------------------------------- #
def test_raw_layer_has_no_zeros_so_missing_is_unambiguous(adata):
    """If `raw` held zeros we could not tell "not measured" from "measured 0"."""
    raw = pfx.matrices(adata)["raw"]
    assert int((raw == 0).sum()) == 0, "raw now contains zeros; revisit the definition"
    assert int(np.isnan(raw).sum()) > 0, "raw has no missing values at all"


def test_detection_uses_raw_and_never_the_imputed_matrix(adata, cfg, cells):
    """Counts must come from `raw`, not from X, which has no gaps left."""
    X = np.asarray(adata.X, dtype=float)
    assert int(np.isnan(X).sum()) == 0, "X is expected to be fully imputed"
    raw = pfx.matrices(adata)["raw"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for cn, t in cells.items():
        comp, ref = pfx.contrast_conditions(cn)
        t = t.set_index("protein_id")
        for c, col in ((ref, "detected_reference"), (comp, "detected_comparison")):
            want = (~np.isnan(raw[cond == c])).sum(axis=0)
            got = t[col].reindex(adata.var_names.astype(str)).to_numpy()
            assert np.array_equal(want, got), f"{cn}/{c}: counts are not from raw"
            # and the imputed matrix would have given a different answer
            assert (np.isfinite(X[cond == c]).sum(axis=0) != want).any()


def test_detection_counts_never_exceed_the_replicates_available(adata, cfg, cells):
    n = adata.obs["CONDITION"].astype(str).value_counts().to_dict()
    for cn, t in cells.items():
        comp, ref = pfx.contrast_conditions(cn)
        assert t.detected_reference.between(0, n[ref]).all()
        assert t.detected_comparison.between(0, n[comp]).all()
        assert int(t.n_replicates_reference.iloc[0]) == n[ref]
        assert int(t.n_replicates_comparison.iloc[0]) == n[comp]


# --------------------------------------------------------------------------- #
# the grid
# --------------------------------------------------------------------------- #
def test_every_protein_lands_in_exactly_one_cell(adata, cfg, cells):
    for cn, t in cells.items():
        assert len(t) == adata.n_vars
        assert t.protein_id.is_unique
        assert set(t.protein_id) == set(adata.var_names.astype(str))
        assert t.cell.notna().all()


def test_cell_counts_sum_to_the_protein_universe(adata, cells):
    for cn, t in cells.items():
        M = F.detection_matrix(t)
        assert int(M.sum()) == adata.n_vars, f"{cn}: {M.sum()} != {adata.n_vars}"
        # and the matrix agrees with a straight groupby of the same frame
        g = t.groupby(["detected_comparison", "detected_reference"]).size()
        for (y, x), v in g.items():
            assert M[y, x] == v, f"{cn}: cell {x},{y}"


def test_the_matrix_matches_a_recount_from_raw(adata, cfg, cells):
    """An independent recount, not reusing observed_counts()."""
    raw = pfx.matrices(adata)["raw"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for cn, t in cells.items():
        comp, ref = pfx.contrast_conditions(cn)
        M = F.detection_matrix(t)
        check = np.zeros_like(M)
        for i in range(adata.n_vars):
            x = int(np.isfinite(raw[cond == ref, i]).sum())
            y = int(np.isfinite(raw[cond == comp, i]).sum())
            check[y, x] += 1
        assert np.array_equal(M, check), f"{cn}: matrix disagrees with a recount"


def test_proteins_detected_in_neither_condition_are_kept_not_dropped(adata, cells):
    """They belong in cell 0,0 - they were quantified in the third condition."""
    for cn, t in cells.items():
        n00 = int(((t.detected_reference == 0) & (t.detected_comparison == 0)).sum())
        assert F.detection_matrix(t)[0, 0] == n00
        assert len(t) == adata.n_vars, "the universe shrank"


# --------------------------------------------------------------------------- #
# the table behind the interactive page
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="session")
def stats(cfg):
    p = cfg["output_dir"] / "two_by_two" / "integrated_per_protein.csv.gz"
    if not p.exists():
        pytest.skip("2x2 table not built")
    return pd.read_csv(p, dtype={"protein_id": str})


def test_table_marks_missing_intensities_rather_than_writing_zero(adata, cfg, cells,
                                                                  stats):
    cn = cfg["contrasts"][0]
    comp, ref = pfx.contrast_conditions(cn)
    cols, rows = F.detection_table(adata, cfg, cn, cells[cn], stats, pfx)
    raw = pfx.matrices(adata)["raw"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    rep_idx = [int(j) for c in (ref, comp) for j in np.where(cond == c)[0]]
    first = cols.index(f"{ref} run " + str(
        [s.split("_")[0] for s in adata.obs_names.astype(str)][rep_idx[0]]) +
        " intensity")
    for i in range(0, adata.n_vars, 37):
        r = rows[i]
        for k, j in enumerate(rep_idx):
            v = raw[j, i]
            cell = r[first + k]
            if np.isnan(v):
                assert cell is None, "a missing intensity became a number"
            else:
                assert cell is not None and abs(cell - float(v)) <= 1e-5 * abs(v)


def test_table_summaries_use_observed_values_only(adata, cfg, cells, stats):
    cn = cfg["contrasts"][0]
    comp, ref = pfx.contrast_conditions(cn)
    cols, rows = F.detection_table(adata, cfg, cn, cells[cn], stats, pfx)
    jr = cols.index(f"Median observed intensity, {ref}")
    raw = pfx.matrices(adata)["raw"]
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for i in range(0, adata.n_vars, 23):
        obs = raw[cond == ref, i]
        obs = obs[np.isfinite(obs)]
        got = rows[i][jr]
        if obs.size == 0:
            assert got is None, "a protein with no observation got a summary"
        else:
            # the median of the OBSERVED values; treating gaps as 0 would differ
            assert abs(got - float(np.median(obs))) <= 1e-5 * abs(np.median(obs))


def test_table_says_not_estimable_rather_than_substituting_a_number(adata, cfg,
                                                                    cells, stats):
    cn = cfg["contrasts"][0]
    cols, rows = F.detection_table(adata, cfg, cn, cells[cn], stats, pfx)
    st = stats[stats.contrast == cn].set_index("protein_id").reindex(
        adata.var_names.astype(str))
    for key, lab in (("all_impute", "Biozentrum"),
                     ("cc_impute", "Common-reference limma"),
                     ("all_proda", "proDA")):
        jf = cols.index(f"{lab} log2 fold change")
        jq = cols.index(f"{lab} adjusted p (q)")
        miss = ~st[f"estimable_{key}"].to_numpy(dtype=bool)
        assert miss.sum() == sum(1 for i in range(len(rows)) if rows[i][jf] is None), \
            f"{lab}: not-estimable count does not match the source"
        for i in np.where(miss)[0]:
            assert rows[i][jf] is None and rows[i][jq] is None


def test_table_statistics_are_the_existing_results_unchanged(adata, cfg, cells, stats):
    cn = cfg["contrasts"][0]
    cols, rows = F.detection_table(adata, cfg, cn, cells[cn], stats, pfx)
    st = stats[stats.contrast == cn].set_index("protein_id").reindex(
        adata.var_names.astype(str))
    jf = cols.index("Biozentrum log2 fold change")
    for i in range(0, adata.n_vars, 29):
        if rows[i][jf] is None:
            continue
        want = float(st["log2fc_all_impute"].iloc[i])
        assert abs(rows[i][jf] - want) <= 1e-5 * max(abs(want), 1e-9)


# --------------------------------------------------------------------------- #
# the exported CSV
# --------------------------------------------------------------------------- #
def test_exported_csv_matches_the_figure(cfg, cells):
    for cn, t in cells.items():
        p = cfg["output_dir"] / "detection" / f"detection_cells_{cn}.csv"
        if not p.exists():
            pytest.skip("detection CSVs not built")
        d = pd.read_csv(p, dtype={"protein_id": str})
        assert len(d) == len(t)
        assert set(d.protein_id) == set(t.protein_id)
        m = d.set_index("protein_id").reindex(t.protein_id)
        assert (m.detected_reference.to_numpy() == t.detected_reference.to_numpy()).all()
        assert (m.detected_comparison.to_numpy()
                == t.detected_comparison.to_numpy()).all()
        assert (m.cell.to_numpy() == t.cell.to_numpy()).all()
