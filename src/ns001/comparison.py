"""Data for the analysis comparison page (output/methodological_evaluation/analysis_comparison.html).

Six analyses of the same 3,582 protein groups and 15 runs, in a 3 × 2 grid:

    statistical method                         median normalisation   median normalisation
                                               (all proteins)         (common reference)
    three-condition limma with imputation      A                      B
    three-condition proDA                      C                      D
    pairwise proDA                             E                      F

Every analysis uses one of the two normalised matrices computed over all 15 runs; the pairwise
fits use the comparison's ten columns of that same matrix, so the per-run offsets are identical
in all analyses of a column. Nothing is fitted here and no q-value is recomputed: each analysis
keeps its own Benjamini–Hochberg q, computed per comparison over all 3,582 protein groups.

D is the primary analysis and F its pairwise sensitivity analysis; A is the Biozentrum's analysis.

Sources (read-only):
    A  input/*.h5ad varm (the Biozentrum result file: log2fc, se_ebayes, q_ebayes)
    B  output/statistics/limma_with_imputation_common_reference.csv.gz
    C  output/statistics/proda_three_condition.tsv.gz, normalisation all_proteins
    D  output/statistics/proda_three_condition.tsv.gz, normalisation common_reference
    E  output/statistics/proda_pairwise.tsv.gz, normalisation all_proteins
    F  output/statistics/proda_pairwise.tsv.gz, normalisation common_reference
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C, inputs, results as R, style as S

ANALYSES = {   # key -> (statistical method, normalisation tag, short label)
    "A": ("Three-condition limma with imputation", "all_proteins", "limma · all proteins"),
    "B": ("Three-condition limma with imputation", "common_reference", "limma · common ref."),
    "C": ("Three-condition proDA", "all_proteins", "3-cond. proDA · all proteins"),
    "D": ("Three-condition proDA", "common_reference", "3-cond. proDA · common ref."),
    "E": ("Pairwise proDA", "all_proteins", "pairwise proDA · all proteins"),
    "F": ("Pairwise proDA", "common_reference", "pairwise proDA · common ref."),
}
NOTES = {"A": "the Biozentrum's analysis", "D": "primary analysis", "F": "sensitivity analysis"}
NORM_LABEL = {"all_proteins": "Median normalisation (all proteins)",
              "common_reference": "Median normalisation (common reference)"}

# Status of one protein in one analysis and comparison (thresholds from config.py)
NOT_ESTIMABLE, SIG_UP, SIG_DOWN, FAILS_Q, FAILS_FC, FAILS_BOTH = range(6)

# The three acyl-CoA synthetases followed in detail; all others are found by description.
TRACKED_ACS = ("Q8I0V8", "Q7KQL7;Q9U8K3", "O96230")   # PF3D7_0401900, PF3D7_1479000, PF3D7_0215000


def status(fc, q, estimable) -> np.ndarray:
    fc, q = np.asarray(fc, float), np.asarray(q, float)
    est = np.asarray(estimable, bool) & np.isfinite(fc) & np.isfinite(q)
    q_ok, fc_ok = q < C.Q_CUTOFF, np.abs(fc) >= C.FC_CUTOFF
    s = np.full(fc.shape, FAILS_BOTH, dtype=int)
    s[~q_ok & fc_ok] = FAILS_Q
    s[q_ok & ~fc_ok] = FAILS_FC
    s[q_ok & fc_ok & (fc > 0)] = SIG_UP
    s[q_ok & fc_ok & (fc < 0)] = SIG_DOWN
    s[~est] = NOT_ESTIMABLE
    return s


def _biozentrum(ids, detected, meta) -> pd.DataFrame:
    """Panel A from the delivered result file. ProteoFlux neutralises a comparison in which the
    protein is quantified in no run of either condition (log2FC 0, q 1): marked not estimable."""
    a = inputs.h5ad()
    names = [str(x) for x in a.uns["contrast_names"]]
    rows = []
    for j, cn in enumerate(names):
        first, second = C.PAIRS[cn]
        n1 = detected[meta.loc[meta.condition == first, "sample"]].sum(axis=1)
        n2 = detected[meta.loc[meta.condition == second, "sample"]].sum(axis=1)
        rows.append(pd.DataFrame({
            "protein_id": a.var_names.astype(str), "contrast": cn,
            "log2fc": np.asarray(a.varm["log2fc"])[:, j], "se": np.asarray(a.varm["se_ebayes"])[:, j],
            "qvalue": np.asarray(a.varm["q_ebayes"])[:, j],
            "estimable": ((n1 + n2) > 0).reindex(a.var_names.astype(str)).to_numpy()}))
    t = pd.concat(rows, ignore_index=True)
    assert set(t.protein_id) == set(ids)
    return t


def load_results() -> dict[str, pd.DataFrame]:
    """analysis key -> long table protein_id, contrast, log2fc, se, qvalue, estimable."""
    meta = inputs.metadata()
    detected = inputs.detected()
    ids = detected.index
    out = {"A": _biozentrum(ids, detected, meta)}
    b = pd.read_csv(C.STATISTICS / "limma_with_imputation_common_reference.csv.gz", dtype={"protein_id": str})
    out["B"] = b[["protein_id", "contrast", "log2fc", "se", "qvalue", "estimable"]]
    for f, keys in (("proda_three_condition.tsv.gz", "CD"), ("proda_pairwise.tsv.gz", "EF")):
        t = pd.read_csv(C.STATISTICS / f, sep="\t", dtype={"protein_id": str})
        for key, norm in zip(keys, C.NORMALISATIONS):
            s = t[t.normalisation == norm].copy()
            s["estimable"] = np.isfinite(s.pvalue) & np.isfinite(s.log2fc)
            out[key] = s[["protein_id", "contrast", "log2fc", "se", "qvalue", "estimable"]]
    for k, t in out.items():   # one row per protein group and comparison, same identifiers
        assert len(t) == 3 * len(ids) and not t.duplicated(["protein_id", "contrast"]).any(), k
        assert set(t.protein_id) == set(ids), k
    return out


def protein_table() -> pd.DataFrame:
    """Annotation, runs measured per condition and the biological exclusion, in h5ad order."""
    meta = inputs.metadata()
    det = inputs.detected()
    prot = inputs.proteins()
    t = pd.DataFrame(index=det.index)
    t["gene_names"] = prot.gene_names.reindex(t.index).fillna("").astype(str)
    t["description"] = prot.description.reindex(t.index).fillna("").astype(str)
    for c in C.CONDITIONS:
        t[f"n_{c}"] = det[meta.loc[meta.condition == c, "sample"]].sum(axis=1).astype(int)
    t["pi_rule"] = R.exclusion_rules_matched(prot, inputs.biological_exclusion_rules()).reindex(t.index).fillna("")
    t["acyl_coa_synthetase"] = t.description.str.contains(r"acyl[- ]coa synthetase", case=False)
    t["n_complete"] = det.all(axis=1)
    return t


def wide(results: dict[str, pd.DataFrame], proteins: pd.DataFrame) -> pd.DataFrame:
    """One row per protein group and comparison, the six analyses side by side, with status."""
    frames = []
    for cn in C.CONTRASTS:
        first, second = C.PAIRS[cn]
        w = proteins.copy()
        w.insert(0, "contrast", cn)
        w["min_runs"] = np.minimum(w[f"n_{first}"], w[f"n_{second}"])
        w["passes_coverage"] = w.min_runs >= C.MIN_RUNS
        for k, t in results.items():
            s = t[t.contrast == cn].set_index("protein_id").reindex(w.index)
            w[f"log2fc_{k}"], w[f"q_{k}"], w[f"se_{k}"] = s.log2fc, s.qvalue, s.se
            w[f"estimable_{k}"] = s.estimable.astype(bool)
            w[f"status_{k}"] = status(s.log2fc, s.qvalue, s.estimable)
        frames.append(w.rename_axis("protein_id").reset_index())
    return pd.concat(frames, ignore_index=True)


def _round(x, digits):
    return [None if not np.isfinite(v) else float(f"{v:.{digits}g}") for v in np.asarray(x, float)]


def payload(w: pd.DataFrame, proteins: pd.DataFrame) -> dict:
    """Everything the page needs, as JSON-ready lists in one protein order."""
    ids = list(proteins.index)
    gene = proteins.gene_names.str.split(";").str[0].replace("", np.nan).fillna(pd.Series(ids, index=proteins.index))
    stats = {}
    for cn in C.CONTRASTS:
        s = w[w.contrast == cn].set_index("protein_id").reindex(ids)
        stats[cn] = {k: {"fc": _round(s[f"log2fc_{k}"], 6), "q": _round(s[f"q_{k}"], 6),
                         "se": _round(s[f"se_{k}"], 4), "s": s[f"status_{k}"].astype(int).tolist()}
                     for k in ANALYSES}
    return {
        "thresholds": {"q": C.Q_CUTOFF, "fc": C.FC_CUTOFF, "min_runs": C.MIN_RUNS},
        "n_complete": int(proteins.n_complete.sum()),
        "analyses": [{"key": k, "method": m, "norm": NORM_LABEL[n], "short": sh, "note": NOTES.get(k, "")}
                     for k, (m, n, sh) in ANALYSES.items()],
        "contrasts": [{"key": cn, "first": C.PAIRS[cn][0], "second": C.PAIRS[cn][1], "label": C.LABEL[cn]}
                      for cn in C.CONTRASTS],
        "colours": {**S.CONDITION_COLOURS, "acs": S.OKABE_ITO["purple"], "reference": S.REF_GREY,
                    "grey": S.BACKGROUND_GREY, "note": S.NOTE_GREY},
        "proteins": {
            "id": ids, "gene": gene.tolist(), "genes": proteins.gene_names.tolist(),
            "desc": proteins.description.str.split(";").str[0].tolist(),
            "n": {c: proteins[f"n_{c}"].astype(int).tolist() for c in C.CONDITIONS},
            "pi": proteins.pi_rule.tolist(), "acs": proteins.acyl_coa_synthetase.astype(int).tolist()},
        "tracked": [ids.index(p) for p in TRACKED_ACS],
        "stats": stats,
    }

