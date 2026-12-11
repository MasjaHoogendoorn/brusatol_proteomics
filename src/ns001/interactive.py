"""output/figures/volcano_interactive.html: the primary analysis (Figure 4a-c) as one
self-contained page (plotly.js and the data embedded; opens offline). The page can show or
hide proteins by the two reporting criteria, find proteins and show details on hover; it
never changes a fold change or a q-value. No statistics are computed here."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import plotly

from . import config as C, results as R, style as S

TEMPLATE = Path(__file__).parent / "templates" / "volcano_interactive.html"
PLOTLY_JS = Path(plotly.__file__).parent / "package_data" / "plotly.min.js"


def payload(d, rules) -> dict:
    cat = R.exclusion_categories(rules)
    r = d.results
    span = float(np.ceil(r.log2fc.abs().max() + 0.5))
    top = float(np.ceil(-np.log10(r.qvalue.min()) + 0.5))
    comparisons = []
    for cn in C.CONTRASTS:
        t = r[r.comparison == C.LABEL[cn]]
        excl = t.biological_exclusion.map(lambda s: "; ".join(sorted({cat.get(x, x) for x in s.split("; ")})) if s else "")
        comparisons.append({
            "key": cn, "label": C.LABEL[cn], "first": C.PAIRS[cn][0], "second": C.PAIRS[cn][1],
            "id": t.protein_id.tolist(), "gene": t.gene_names.map(lambda s: str(s).split(";")[0]).tolist(),
            "desc": t.description.astype(str).str.split(";").str[0].tolist(),
            "fc": t.log2fc.round(5).tolist(), "q": [float(f"{v:.6g}") for v in t.qvalue],
            "runs": [f"{a} / {b} / {c}" for a, b, c in zip(t.runs_WT, t.runs_A, t.runs_B)],
            "wq": t.well_quantified.astype(bool).tolist(), "excl": excl.tolist(),
            "sig": t.significant.astype(bool).tolist()})
    return {"thresholds": {"q": C.Q_CUTOFF, "fc": C.FC_CUTOFF, "min_runs": C.MIN_RUNS},
            "range": {"x": [-span, span], "y": [0, top]},
            "colours": {**S.CONDITION_COLOURS, "grey": S.BACKGROUND_GREY, "ref": S.REF_GREY},
            "comparisons": comparisons}


def write(d, rules, path) -> Path:
    data = payload(d, rules)
    js = PLOTLY_JS.read_text(encoding="utf-8")
    assert "</script" not in js
    html = TEMPLATE.read_text(encoding="utf-8")
    for key, value in {"__NOTE__": S.NOTE_GREY, "__NREF__": f"{int(d.complete.sum()):,}",
                       "__NPROT__": f"{len(d.proteins):,}", "__Q__": f"{C.Q_CUTOFF:g}", "__FC__": f"{C.FC_CUTOFF:g}",
                       "__MINRUNS__": str(C.MIN_RUNS)}.items():
        assert key in html, key
        html = html.replace(key, value)
    blob = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("</", "<\\/")
    html = html.replace("__DATA__", blob).replace("/*__PLOTLY__*/", js)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(html, encoding="utf-8")
    return Path(path)
