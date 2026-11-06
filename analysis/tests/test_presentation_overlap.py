"""Stage 11 - the five-approach overlap slides.

The slide claims that a haloed protein group is significant in all five
configurations. These tests check that claim, and pin the two facts about the
configurations that a reader could otherwise get wrong: that A and C are the
same statistics, and that no filtered proDA fit exists to pair with B and C.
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
    return {cn: F.five_sets(long, cn, cfg) for cn in cfg["contrasts"]}


# --------------------------------------------------------------------------- #
# the configurations really exist, and are what the slide says they are
# --------------------------------------------------------------------------- #
def test_all_five_configurations_resolve_to_real_result_columns(long):
    assert len(F.FIVE) == 5
    for _, k, _, _, _ in F.FIVE:
        for c in (f"log2fc_{k}", f"q_{k}", f"estimable_{k}"):
            assert c in long.columns, f"{c} missing; configuration {k} does not exist"


def test_no_coverage_or_biology_filtered_proda_fit_exists(cfg):
    """Pinned: D and E are unfiltered because nothing else is available.

    If a filtered proDA fit is ever produced, this fails and the slide's
    wording - and the asymmetry it warns about - has to be revisited.
    """
    refit = cfg["output_dir"] / "filtering" / "refit" / "refit_long.csv.gz"
    if refit.exists():
        r = pd.read_csv(refit, nrows=5)
        assert "q_refit" in r.columns and "q_proda" not in r.columns, \
            "the stage 4b refit now carries proDA; reconsider configurations D and E"
    tbt = cfg["output_dir"] / "two_by_two" / "significance_counts.csv"
    if tbt.exists():
        c = pd.read_csv(tbt)
        assert c.n_tested.nunique() == 1 and int(c.n_tested.iloc[0]) == 3582, \
            "a 2x2 arm is no longer on the full protein set"


def test_configurations_a_and_b_are_the_same_statistics(cfg, built):
    """The filter is descriptive, so A and B differ only in what is shown."""
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        assert uni["B"] <= uni["A"], f"{cn}: the filtered universe is not a subset"
        assert (sig["A"] & eligible) == (sig["B"] & eligible), \
            f"{cn}: A and B disagree inside the eligible set; the filter is not " \
            "descriptive any more"


def test_panel_letters_match_the_configuration_names(cfg):
    """A row of the summary CSV names the panel it describes."""
    assert [n for n, *_ in F.FIVE] == ["A", "B", "C", "D", "E"]
    # top row limma, bottom row proDA
    assert [k for _, k, *_ in F.FIVE] == [
        "all_impute", "all_impute", "cc_impute", "all_proda", "cc_proda"]
    assert [f for _, _, f, _, _ in F.FIVE] == [False, True, True, False, False]


def test_fold_change_directions_are_consistent_across_the_five(cfg, built):
    for cn, (s, *_rest) in built.items():
        ref = s["log2fc_all_impute"].to_numpy(dtype=float)
        for _, k, _, _, _ in F.FIVE:
            v = s[f"log2fc_{k}"].to_numpy(dtype=float)
            ok = np.isfinite(ref) & np.isfinite(v)
            assert np.corrcoef(ref[ok], v[ok])[0, 1] > 0, f"{cn}/{k}: direction flipped"


# --------------------------------------------------------------------------- #
# the overlap
# --------------------------------------------------------------------------- #
def test_eligibility_is_the_intersection_of_the_five_universes(cfg, built):
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        assert eligible == set.intersection(*uni.values())
        for name in uni:
            assert sig[name] <= uni[name], f"{cn}/{name}: a hit outside its universe"


def test_the_shared_set_is_significant_in_every_approach(cfg, built):
    thr = float(cfg["qvalue_threshold"])
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        assert shared <= eligible, f"{cn}: a shared group is not eligible"
        for name, k, filt, _, _ in F.FIVE:
            assert shared <= sig[name], f"{cn}/{name}: a shared group is not its hit"
            for pid in shared:
                assert float(s.loc[pid, f"q_{k}"]) < thr, f"{cn}/{name}/{pid}"


def test_direction_agreement_is_computed_not_assumed(cfg, built):
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        agree = F.five_direction_agrees(s, shared)
        assert agree <= shared
        for pid in shared:
            signs = {np.sign(float(s.loc[pid, f"log2fc_{k}"]))
                     for _, k, _, _, _ in F.FIVE}
            assert (len(signs) == 1) == (pid in agree), f"{cn}/{pid}"


def test_a_contrast_with_no_overlap_highlights_nothing(cfg, built):
    """B vs WT has an empty intersection; the slide must say so, not hide it."""
    empties = [cn for cn, (_, _, _, _, _, sh) in built.items() if not sh]
    assert "B_vs_WT" in empties, \
        "B vs WT now has an overlap; check the slide still reads correctly"


# --------------------------------------------------------------------------- #
# the exports
# --------------------------------------------------------------------------- #
def test_overlap_csv_matches_the_highlighted_set(cfg, built):
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        p = cfg["output_dir"] / "presentation" / f"overlap_five_{cn}.csv"
        if not p.exists():
            pytest.skip("presentation tables not built")
        d = pd.read_csv(p, dtype={"protein_id": str})
        assert len(d) == len(shared), f"{cn}: {len(d)} rows for {len(shared)} shared"
        assert set(d.protein_id) == shared, f"{cn}: the CSV is not the shared set"
        # a contrast with no overlap must still write a usable header
        for _, k, _, label, note in F.FIVE:
            assert any(c.endswith("log2FC") and label in c for c in d.columns), \
                f"{cn}: no log2FC column for {label}"
        assert "same_direction_in_all_five" in d.columns


def test_summary_csv_matches_the_figure(cfg, built):
    p = cfg["output_dir"] / "presentation" / "overlap_summary.csv"
    if not p.exists():
        pytest.skip("presentation tables not built")
    d = pd.read_csv(p)
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        pretty = cn.replace("_vs_", " vs ")
        sub = d[d.contrast == pretty]
        for name, *_ in F.FIVE:
            r = sub[sub.configuration == name].iloc[0]
            assert int(r["protein groups tested"]) == len(uni[name])
            assert int(r["significant"]) == len(sig[name])
            assert int(r["significant but not in all five"]) == len(sig[name] - shared)
        assert int(sub[sub.configuration == "— eligible for overlap"]
                   ["protein groups tested"].iloc[0]) == len(eligible)
        assert int(sub[sub.configuration == "— significant in all five"]
                   ["significant"].iloc[0]) == len(shared)


def test_interactive_highlights_exactly_the_shared_set_and_needs_no_webgl(cfg, long,
                                                                          built):
    pytest.importorskip("plotly")
    for cn, (s, combined, uni, sig, eligible, shared) in built.items():
        fig, _ = F.five_overlap_interactive(cfg, Path("/tmp"), long, cn, pfx)
        assert not [t.type for t in fig.data if t.type and "gl" in t.type]
        halo = [t for t in fig.data if t.name == "significant in all five"]
        # three stacked traces per panel that has any shared protein
        assert len(halo) == (15 if shared else 0), f"{cn}: {len(halo)} halo traces"
        for t in halo:
            assert len(t.x) == len(shared)
        real = [t for t in fig.data if t.customdata is not None]
        for i, (name, k, filt, _, _) in enumerate(F.FIVE):
            axis = "x" + ("" if i == 0 else str(i + 1))
            tr = [t for t in real if t.xaxis == axis]
            assert sum(len(t.x) for t in tr) == len(uni[name]), f"{cn}/{name}"
            s_drawn = sum(len(t.x) for t in tr if not t.name.startswith("not"))
            assert s_drawn == len(sig[name]), f"{cn}/{name}: {s_drawn} significant"
