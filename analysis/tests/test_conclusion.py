"""Stage 10 - the conclusion figure.

Two claims: both panels show the same coverage-filtered protein set, and the
Biozentrum side is the project's existing descriptive filtering result rather
than a new one. Both are checked against the tables stages 4b and 7 wrote.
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
def long(cfg):
    p = cfg["output_dir"] / "two_by_two" / "integrated_per_protein.csv.gz"
    if not p.exists():
        pytest.skip("2x2 table not built")
    return pd.read_csv(p, dtype={"protein_id": str})


@pytest.fixture(scope="session")
def built(cfg, long):
    return {cn: F.conclusion_sets(long, cn, cfg, pfx) for cn in cfg["contrasts"]}


def test_both_panels_use_one_and_the_same_protein_set(cfg, built):
    """The whole point of the figure: the model is the only thing that differs."""
    for cn, (s, sets) in built.items():
        for k, _ in F.CONC:
            assert sets[k] <= set(s.index), f"{cn}/{k}: a hit is outside the panel set"
        assert s.index.is_unique
        assert s["passes_contrast_coverage"].all(), "an unfiltered protein got in"


def test_the_filtered_set_is_the_contrast_specific_coverage_rule(cfg, built):
    d = cfg["output_dir"] / "filtering" / "contrast" / "analysis_a_by_strategy.csv"
    if not d.exists():
        pytest.skip("stage 4b tables not built")
    a = pd.read_csv(d)
    for cn, (s, _) in built.items():
        want = int(a[(a.contrast == cn)
                     & (a.strategy == "coverage")].testing_universe.iloc[0])
        assert len(s) == want, f"{cn}: {len(s)} proteins, stage 4b kept {want}"


def test_the_biozentrum_panel_reproduces_the_s5_panel(cfg, built):
    """Not a new analysis: the same protein groups S5 already draws.

    Significance here is q < 0.05 AND |log2FC| >= 1 on the coverage-filtered
    set, which is exactly S5's "Contrast-specific >=3/5" panel. Re-derived from
    stage 4b's per-protein table rather than taken from a summary column, so a
    change in either place is caught.
    """
    d = cfg["output_dir"] / "filtering" / "contrast" / "analysis_a_per_protein.csv.gz"
    if not d.exists():
        pytest.skip("stage 4b tables not built")
    long = pd.read_csv(d, dtype={"protein_id": str})
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg["log2fc_threshold"])
    for cn, (_, sets) in built.items():
        t = long[(long.contrast == cn) & (long.strategy == "coverage") & long.retained]
        want = set(t.protein_id[(t.q_original < thr) & (t.log2fc.abs() >= fcthr)])
        assert sets["all_impute"] == want, \
            f"{cn}: {len(sets['all_impute'])} drawn, S5 draws {len(want)}"


def test_no_statistic_is_recomputed_for_the_figure(cfg, long, built):
    """Each panel reads its own method's q straight from the 2x2 table.

    Significance is q < 0.05 AND |log2FC| >= 1, the project contract.
    """
    thr = float(cfg["qvalue_threshold"])
    fcthr = float(cfg["log2fc_threshold"])
    for cn, (s, sets) in built.items():
        src = long[long.contrast == cn].set_index("protein_id")
        for k, _ in F.CONC:
            for pid in list(sets[k])[:40]:
                assert bool(src.loc[pid, f"estimable_{k}"])
                assert float(src.loc[pid, f"q_{k}"]) < thr
                assert abs(float(src.loc[pid, f"log2fc_{k}"])) >= fcthr
            # and nothing significant was left out
            est = s[f"estimable_{k}"].to_numpy(dtype=bool)
            q = s[f"q_{k}"].to_numpy(dtype=float)
            fc = s[f"log2fc_{k}"].to_numpy(dtype=float)
            assert int((est & (q < thr) & (np.abs(fc) >= fcthr)).sum()) == len(sets[k])


def test_the_three_agreement_counts_partition_the_union(cfg, built):
    for cn, (_, sets) in built.items():
        B, P = sets["all_impute"], sets["all_proda"]
        assert len(B - P) + len(B & P) + len(P - B) == len(B | P), f"{cn}"
        assert (B - P) | (B & P) == B
        assert (P - B) | (B & P) == P


def test_the_agreed_protein_table_matches_the_sets(cfg, built):
    for cn, (_, sets) in built.items():
        p = cfg["output_dir"] / "conclusion" / f"agreed_{cn}.csv"
        if not p.exists():
            pytest.skip("conclusion tables not built")
        d = pd.read_csv(p, dtype={"protein_id": str})
        shared = sets["all_impute"] & sets["all_proda"]
        assert set(d.protein_id) == shared, f"{cn}: agreed table is not the overlap"
        assert len(d) == len(shared)


def test_summary_table_agrees_with_the_figure(cfg, built):
    p = cfg["output_dir"] / "conclusion" / "agreement_summary.csv"
    if not p.exists():
        pytest.skip("conclusion tables not built")
    d = pd.read_csv(p).set_index("contrast")
    for cn, (s, sets) in built.items():
        r = d.loc[cn.replace("_vs_", " vs ")]
        B, P = sets["all_impute"], sets["all_proda"]
        assert int(r["protein groups after the >=3/5 coverage filter"]) == len(s)
        assert int(r["Biozentrum significant"]) == len(B)
        assert int(r["proDA significant"]) == len(P)
        assert int(r["significant in both"]) == len(B & P)
        assert int(r["Biozentrum only"]) == len(B - P)
        assert int(r["proDA only"]) == len(P - B)


def test_interactive_matches_the_static_counts_and_needs_no_webgl(cfg, long, built):
    pytest.importorskip("plotly")
    thr = float(cfg["qvalue_threshold"])
    for cn, (s, sets) in built.items():
        fig, _ = F.conclusion_interactive(cfg, Path("/tmp"), long, cn, pfx)
        gl = [t.type for t in fig.data if t.type and "gl" in t.type]
        assert not gl, f"{cn}: WebGL trace {gl}"
        for c, (k, _) in enumerate(F.CONC, start=1):
            axis = "x" + ("" if c == 1 else str(c))
            tr = [t for t in fig.data if t.xaxis == axis]
            est = int(s[f"estimable_{k}"].sum())
            # the agreed set is drawn as three stacked traces to make the halo;
            # only the top one carries customdata, so counting hoverable points
            # counts each protein once
            real = [t for t in tr if t.customdata is not None]
            drawn = sum(len(t.x) for t in real)
            assert drawn == est, f"{cn}/{k}: {drawn} hoverable for {est} estimable"
            both = sum(len(t.x) for t in real
                       if t.name == "significant in both methods")
            assert both == len(sets["all_impute"] & sets["all_proda"])
            sig = sum(len(t.x) for t in real if not t.name.startswith("not"))
            assert sig == len(sets[k]), f"{cn}/{k}: {sig} significant drawn"
            # and the halo layers sit under the point they ring, never over it
            halo = [t for t in tr if t.customdata is None
                    and t.name == "significant in both methods"]
            assert len(halo) == (2 if both else 0), f"{cn}/{k}: {len(halo)} halo layers"
            assert all(len(t.x) == both for t in halo)
        bars = [t for t in fig.data if t.type == "bar"]
        assert len(bars) == 1
        assert list(bars[0].x) == [len(sets["all_proda"] - sets["all_impute"]),
                                   len(sets["all_impute"] & sets["all_proda"]),
                                   len(sets["all_impute"] - sets["all_proda"])]
