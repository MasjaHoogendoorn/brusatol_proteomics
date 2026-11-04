"""The 2 x 2: matrix equivalence, missingness preservation, contrast signs and
protein alignment. These are the controls the design rests on - if any fails,
a difference between two cells of the table is not the difference it claims."""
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
ANALYSES = pfx.TBT_ORDER
NORM = {k: pfx.TWO_BY_TWO[k]["matrix"] for k in ANALYSES}
MODEL = {k: pfx.TWO_BY_TWO[k]["model"] for k in ANALYSES}


@pytest.fixture(scope="session")
def cfg():
    return pfx.load_config()


@pytest.fixture(scope="session")
def adata(cfg):
    return pfx.load_h5ad(cfg)


@pytest.fixture(scope="session")
def tdir(cfg):
    d = cfg["output_dir"] / "two_by_two"
    if not (d / "validation.json").exists():
        pytest.skip("2x2 not built; run 07_two_by_two.py")
    return d


@pytest.fixture(scope="session")
def val(tdir):
    return json.loads((tdir / "validation.json").read_text())


@pytest.fixture(scope="session")
def long(tdir):
    return pd.read_csv(tdir / "results_long.csv.gz", dtype={"protein_id": str})


# --------------------------------------------------------------------------- #
# the baseline must stay the baseline
# --------------------------------------------------------------------------- #
def test_the_baseline_still_reproduces_the_delivered_result(val):
    a = val["baseline_vs_shipped"]
    assert a["significant_reproduced"] == a["significant_shipped"]
    assert a["max_abs_dlog2fc"] < 1e-4, a["max_abs_dlog2fc"]
    assert a["max_abs_dq"] < 1e-3, a["max_abs_dq"]


def test_the_original_normalisation_equals_the_shipped_layer(val):
    assert val["max_abs_diff_vs_shipped_normalized"] < 1e-4


# --------------------------------------------------------------------------- #
# matrix equivalence: A/C share one matrix, B/D the other
# --------------------------------------------------------------------------- #
def test_the_two_normalised_matrices_are_different_objects(val):
    assert val["matrices_differ"]
    assert val["sha_N_all"] != val["sha_N_cc"]


def test_proda_received_exactly_the_matrices_limma_received(val):
    assert val["proda_input_matches_all"], "all-proDA did not get all-impute's matrix"
    assert val["proda_input_matches_cc"], "cc-proDA did not get cc-impute's matrix"


def test_missing_values_are_preserved_by_both_normalisations(val, adata):
    assert val["missingness_preserved_all"]
    assert val["missingness_preserved_cc"]
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert val["missing_cells"] == int(np.isnan(raw).sum())


def test_intersection_reference_is_the_complete_case_set(val, adata):
    raw = np.asarray(adata.layers["raw"], dtype=float)
    assert val["n_complete_case_proteins"] == int(np.isfinite(raw).all(axis=0).sum())


def test_the_intersection_normaliser_matches_an_independent_implementation(adata):
    """Re-derive ProteoFlux's branch with pandas rather than the stage's numpy."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "tbt", Path(__file__).resolve().parent.parent / "07_two_by_two.py")
    tbt = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(tbt)
    except ImportError:
        pytest.skip("07_two_by_two.py needs the ProteoFlux environment")
    lg = np.log2(np.clip(np.asarray(adata.layers["raw"], float).T, 1e-10, None))
    got, shift, n = tbt.median_equalization_intersection(lg)
    df = pd.DataFrame(lg)
    ref = df.dropna(axis=0, how="any")
    want = (ref.stack().median() - ref.median(axis=0)).to_numpy()
    assert n == len(ref)
    assert np.allclose(shift, want, atol=1e-10)
    assert np.allclose(got, lg + want[None, :], atol=1e-10, equal_nan=True)


# --------------------------------------------------------------------------- #
# alignment and universes
# --------------------------------------------------------------------------- #
def test_every_analysis_covers_the_same_proteins_and_contrasts(long, adata, cfg):
    ids = set(adata.var_names.astype(str))
    for k in sorted(long.analysis.unique()):
        t = long[long.analysis == k]
        assert set(t.protein_id) == ids, f"{k} tests a different protein set"
        assert set(t.contrast) == set(cfg["contrasts"]), f"{k} has other contrasts"
        assert len(t) == len(ids) * len(cfg["contrasts"])
        assert not t.duplicated(["protein_id", "contrast"]).any()


def test_q_values_are_bh_adjusted_within_each_contrast(long, cfg):
    for (k, cn), g in long.groupby(["analysis", "contrast"]):
        ok = np.isfinite(g.pvalue) & np.isfinite(g.qvalue)
        if ok.sum() < 10:
            continue
        p, q = g.pvalue[ok].to_numpy(), g.qvalue[ok].to_numpy()
        assert (q >= p - 1e-9).all(), f"{k}/{cn}: a q-value is below its p-value"
        o = np.argsort(p)
        assert np.all(np.diff(q[o]) >= -1e-9), f"{k}/{cn}: q is not monotone in p"


# --------------------------------------------------------------------------- #
# contrast signs - the one error that would invert the biology
# --------------------------------------------------------------------------- #
def test_every_analysis_uses_first_minus_second(long, adata, cfg, tdir):
    """A_vs_WT must mean A minus WT in all four, limma and proDA alike.

    Each analysis is checked against the group-mean difference of **its own**
    normalised input, on proteins observed in every run of both conditions.
    Using one shared reference would fail honestly for B and D, whose matrix is
    offset by about 0.46 log2, and would be testing the offset rather than the
    sign. The restriction to complete observations matters too: proDA shrinks
    sparse proteins on purpose, and those carry the most extreme differences.
    """
    inp = tdir / "input"
    mats = {}
    for tag, path in (("all", inp / "matrix_all.tsv"),
                      ("cc", inp / "matrix_cc.tsv")):
        if not path.exists():
            pytest.skip("stage 7 input matrices absent")
        mats[tag] = pd.read_csv(path, sep="\t", index_col=0)
    cond = adata.obs["CONDITION"].astype(str).to_numpy()
    for k in sorted(long.analysis.unique()):
        m = mats[NORM[k]]
        assert list(m.index) == list(adata.var_names.astype(str)), f"{k}: protein order"
        assert list(m.columns) == list(adata.obs_names.astype(str)), f"{k}: sample order"
        arr = m.to_numpy(dtype=float)
        for cn in cfg["contrasts"]:
            a, b = pfx.contrast_conditions(cn)
            rows = np.isin(cond, [a, b])
            full = np.isfinite(arr[:, rows]).all(axis=1)
            ref = (np.nanmean(arr[:, cond == a], axis=1)
                   - np.nanmean(arr[:, cond == b], axis=1))[full]
            got = (long[(long.analysis == k) & (long.contrast == cn)]
                   .set_index("protein_id").log2fc.reindex(m.index).to_numpy())[full]
            ok = np.isfinite(got) & np.isfinite(ref)
            r = np.corrcoef(got[ok], ref[ok])[0, 1]
            assert r > 0.9, f"{k}/{cn}: correlation {r:.3f} with {a} minus {b}"
            frac = float((np.sign(got[ok]) == np.sign(ref[ok])).mean())
            assert frac > 0.9, f"{k}/{cn}: only {frac:.1%} share a sign with {a}-{b}"


def test_limma_and_proda_agree_on_sign_for_well_measured_proteins(cfg, tdir):
    t = pd.read_csv(tdir / "integrated_per_protein.csv.gz", dtype={"protein_id": str})
    w = t[t.evidence == "both >=3/5"]
    for x, y in (("all_impute", "all_proda"), ("cc_impute", "cc_proda")):
        if f"log2fc_{y}" not in w:
            pytest.skip("proDA results absent")
        m = np.isfinite(w[f"log2fc_{x}"]) & np.isfinite(w[f"log2fc_{y}"])
        frac = float((np.sign(w[f"log2fc_{x}"][m]) == np.sign(w[f"log2fc_{y}"][m])).mean())
        assert frac > 0.95, f"{x} vs {y}: only {frac:.1%} share a sign"


# --------------------------------------------------------------------------- #
# the two headlines the figures assert
# --------------------------------------------------------------------------- #
def test_T2_headline_model_moves_only_the_sparsely_measured(tdir):
    """'Normalisation moves the well-measured estimates; the model moves only
    the sparsely measured ones.'"""
    ag = pd.read_csv(tdir / "agreement_by_evidence.csv")
    for cmp_ in ("all_impute vs all_proda", "cc_impute vs cc_proda"):
        s = ag[(ag.comparison == cmp_) & (ag.contrast == "A_vs_WT")].set_index("evidence")
        if s.empty:
            pytest.skip("proDA results absent")
        assert s.loc["both >=3/5", "median_abs_dlog2fc"] < 0.05
        assert s.loc["0/5 in one", "median_abs_dlog2fc"] > 1.0
    # the normalisation effect runs the other way round: it moves the
    # well-measured proteins and barely touches the ones it has to impute
    ab = (ag[(ag.comparison == "all_impute vs cc_impute")
             & (ag.contrast == "A_vs_WT")].set_index("evidence"))
    assert ab.loc["both >=3/5", "median_abs_dlog2fc"] > 0.2
    assert (ab.loc["0/5 in one", "median_abs_dlog2fc"]
            < ab.loc["both >=3/5", "median_abs_dlog2fc"])


def test_T3_headline_fraction_of_limma_hits_resting_on_sparse_data(tdir):
    t = pd.read_csv(tdir / "integrated_per_protein.csv.gz", dtype={"protein_id": str})
    fr = []
    for cn in t.contrast.unique():
        s = t[t.contrast == cn]
        for k in ("all_impute", "cc_impute"):
            n = int(s[f"significant_{k}"].sum())
            if n:
                fr.append(100 * int((s[f"significant_{k}"]
                                     & (s.evidence != "both >=3/5")).sum()) / n)
    assert min(fr) > 40 and max(fr) < 95, f"headline range is now {min(fr):.0f}-{max(fr):.0f}%"


# --------------------------------------------------------------------------- #
# the interactive summary must say what the tables say
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="session")
def page(cfg):
    pytest.importorskip("plotly")
    p = cfg["output_dir"] / "figures" / "interactive" / "two_by_two.html"
    if not p.exists():
        pytest.skip("interactive summary not built")
    return p.read_text()


def test_page_counts_match_the_significance_table(cfg, tdir, page):
    import re
    counts = pd.read_csv(tdir / "significance_counts.csv")
    body = page.split("<h2>1")[1].split("<h2>2")[0]
    rows = re.findall(r"<tr><td>([^<]+)</td>(.*?)</tr>", body, flags=re.S)
    assert len(rows) == len(cfg["contrasts"])
    for name, cells in rows:
        cn = name.replace(" vs ", "_vs_")
        shown = [int(x) for x in re.findall(r"<b>(\d+)</b>", cells)]
        want = [int(counts[(counts.contrast == cn)
                           & (counts.analysis == k)].significant_q.iloc[0])
                for k in ANALYSES]
        assert shown == want, f"{cn}: page {shown}, table {want}"


def test_page_robust_table_matches_the_robust_file(tdir, page):
    r = pd.read_csv(tdir / "robust_proteins.csv", dtype={"protein_id": str})
    section = page.split("<h2>4")[1].split("<h2>Method")[0]
    assert section.count("<tr>") - 1 == len(r)
    for pid in r.protein_id.unique():
        assert f"<td>{pid}</td>" in section, f"{pid} missing from the page"


def test_page_is_self_contained_and_quotes_its_controls(tdir, page, val):
    assert page.count("Plotly.newPlot") == 3
    # no external script or stylesheet: the file must open with no network.
    # (the string "cdn.plot.ly" does occur inside the embedded bundle itself,
    # so the test looks at tags, not at the text.)
    import re as _re
    external = _re.findall(r'<(?:script|link)[^>]+(?:src|href)\s*=\s*["\']([^"\']+)',
                           page)
    assert not [u for u in external if u.startswith(("http", "//"))], external
    assert str(val["n_complete_case_proteins"]) in page
    assert str(val["missing_cells"]) in page
    assert str(val["n_proteins"]) in page


def test_page_leaves_no_unrendered_placeholder(page):
    import re
    body = re.sub(r"<script.*?</script>", "", page, flags=re.S)
    body = re.sub(r"<style.*?</style>", "", body, flags=re.S)
    assert not re.findall(r"\{[^{}]{0,60}\}", body)
    text = re.sub(r"<[^>]+>", "", body)
    assert "_vs_" not in text, "raw contrast ids are showing"
    assert not re.search(r"\ball[_ ]impute\b", text), "raw analysis keys are showing"
