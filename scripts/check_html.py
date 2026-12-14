#!/usr/bin/env python
"""Check the two interactive pages against the statistics.

Runs the pages' own JavaScript in Node.js (scripts/check_html.js) for several filter and
search settings, and checks that every plotted point has the fold change and q-value of the
stored fit, that the filters show exactly the proteins that meet the reporting criteria, and
that the counts above the panels are correct. Needs Node.js (`node` on PATH).

    python scripts/check_html.py
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from ns001 import comparison as K, config as C, data, figures as F  # noqa: E402

VOLCANO = C.FIGURES / "volcano_interactive.html"
COMPARISON = C.SUPPLEMENTARY / "analysis_comparison.html"


def run(page: Path, views: list[dict]) -> list[dict]:
    node = shutil.which("node")
    if not node:
        raise SystemExit("Node.js not found: load or install it (e.g. `module load nodejs`)")
    out = subprocess.run([node, str(ROOT / "scripts" / "check_html.js"), str(page), json.dumps(views)],
                         check=True, capture_output=True, text=True).stdout
    return json.loads(out)


def points(result, axis):
    xs, ys = [], []
    for t in result["traces"]:
        if t["xaxis"] == axis:
            xs += t["x"]; ys += t["y"]
    return np.array(xs, float), np.array(ys, float)


def same(a, b, tol):
    return len(a) == len(b) and np.allclose(np.sort(a), np.sort(b), atol=tol)


def check_volcano(d) -> None:
    views = [{"cov": True, "excl": True, "find": ""}, {"cov": False, "excl": False, "find": ""},
             {"cov": True, "excl": False, "find": ""}, {"cov": True, "excl": True, "find": "PF3D7_0401900"}]
    res = run(VOLCANO, views)
    tables = F.design_table(d)                      # row 1 three-condition (primary), row 2 pairwise
    for v, r in zip(views, res):
        for i, tab in enumerate(tables.values()):
            for j, cn in enumerate(C.CONTRASTS):
                t = tab[tab.comparison == C.LABEL[cn]]
                keep = np.ones(len(t), bool)
                if v["cov"]:
                    keep &= t.well_quantified.to_numpy(bool)
                if v["excl"]:
                    keep &= (t.biological_exclusion == "").to_numpy()
                t = t[keep]
                n = 3 * i + j
                x, y = points(r, "x" if n == 0 else f"x{n + 1}")
                assert same(x, t.log2fc.to_numpy(), 1e-4), (v, i, cn, "log2FC")
                assert same(y, -np.log10(t.qvalue.to_numpy()), 1e-4), (v, i, cn, "q")
                label = f"{len(t):,} proteins, {int(t.significant.sum())} significant"
                assert label in r["annotations"], (v, i, cn, label, r["annotations"])
        if v["find"]:
            assert all(h == ["PF3D7_0401900"] for h in r["highlight"]), r["highlight"]
        assert all("<b>" in t["hover"][0] for t in r["traces"] if t["hover"])
    print("volcano_interactive.html: points, counts, filters and search match both proDA designs (Figure 4)")


def check_comparison(d) -> None:
    w = K.wide(K.load_results(), K.protein_table())
    views = [{"c": cn, "cov": cov, "pi": pi} for cn in C.CONTRASTS for cov, pi in ((True, True), (False, False))]
    res = run(COMPARISON, views)
    for v, r in zip(views, res):
        x = w[w.contrast == v["c"]]
        keep = np.ones(len(x), bool)
        if v["cov"]:
            keep &= x.passes_coverage.to_numpy()
        if v["pi"]:
            keep &= (x.pi_rule == "").to_numpy()
        for j, k in enumerate(K.ANALYSES):
            s = x[keep & x[f"estimable_{k}"].to_numpy()]
            n = r["counts"][k]
            sig = int(s[f"status_{k}"].isin([K.SIG_UP, K.SIG_DOWN]).sum())
            assert (n["shown"], n["significant"]) == (len(s), sig), (v, k, n, len(s), sig)
            px, py = points(r, "x" if j == 0 else f"x{j + 1}")
            assert same(px, s[f"log2fc_{k}"].to_numpy(), 1e-4), (v, k, "log2FC")
            q = s[f"q_{k}"].to_numpy()
            assert same(py[np.isfinite(py)], -np.log10(q[q > 0]), 1e-4), (v, k, "q")
    # the primary and sensitivity analyses on the page are the stored fits
    r = d.results
    for cn in C.CONTRASTS:
        x = w[w.contrast == cn].set_index("protein_id")
        t = r[r.comparison == C.LABEL[cn]].set_index("protein_id")
        assert np.allclose(x.loc[t.index, "log2fc_D"], t.log2fc) and np.allclose(x.loc[t.index, "q_D"], t.qvalue)
    print("analysis_comparison.html: points and counts match all six analyses, with and without the filters")


if __name__ == "__main__":
    d = data.load()
    check_volcano(d)
    check_comparison(d)
