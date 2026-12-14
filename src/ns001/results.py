"""The results of the primary analysis and the reporting criteria.

Final analysis: median normalisation on a common reference (the proteins measured in all
15 runs), one proDA model of WT, A and B,
no imputation, Benjamini-Hochberg adjustment within each comparison.

Reporting criteria, applied to the fitted results (they never change a fold change or
a q-value):
  significant       q < Q_CUTOFF and |log2 fold change| >= FC_CUTOFF
  well quantified   measured in at least MIN_RUNS of the 5 runs of both compared conditions
  biological exclusion   on the PI's list of protein families that are not plausible
                    results for this experiment (flagged, never removed)
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import config as C

RESULT_LABELS = ("significant, well quantified", "significant, few measurements", "not significant")


def exclusion_rules_matched(proteins: pd.DataFrame, rules: pd.DataFrame) -> pd.Series:
    """For each protein group, the PI's rules its description matches ('' if none).
    A rule matches when one of its patterns occurs in the description (case-insensitive)."""
    low = proteins.description.str.lower()
    hits = {pid: [] for pid in proteins.index}
    for _, r in rules.iterrows():
        for pid in low.index[low.apply(lambda s: any(p in s for p in r.patterns)).to_numpy()]:
            hits[pid].append(r.rule)
    return pd.Series({pid: "; ".join(sorted(set(v))) for pid, v in hits.items()}, name="biological_exclusion")


def runs_measured(detected: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Runs (of 5) in which each protein was measured, per condition."""
    return pd.DataFrame({f"runs_{c}": detected[meta.loc[meta.condition == c, "sample"]].sum(axis=1)
                         for c in C.CONDITIONS})


def result_table(fit: pd.DataFrame, proteins: pd.DataFrame, runs: pd.DataFrame,
                 exclusion: pd.Series) -> pd.DataFrame:
    """One row per protein group and comparison, with the reporting criteria.
    `fit`: proDA results of one normalisation (protein_id, contrast, log2fc, se, pvalue, qvalue)."""
    rows = []
    for cn in C.CONTRASTS:
        first, second = C.PAIRS[cn]
        f = fit[fit.contrast == cn].set_index("protein_id").reindex(proteins.index)
        t = pd.DataFrame({"protein_id": proteins.index, "comparison": C.LABEL[cn],
                          "gene_names": proteins.gene_names, "description": proteins.description})
        t = t.join(runs)
        t[["log2fc", "se", "pvalue", "qvalue"]] = f[["log2fc", "se", "pvalue", "qvalue"]]
        t["significant"] = (t.qvalue < C.Q_CUTOFF) & (t.log2fc.abs() >= C.FC_CUTOFF)
        t["well_quantified"] = np.minimum(t[f"runs_{first}"], t[f"runs_{second}"]) >= C.MIN_RUNS
        t["biological_exclusion"] = exclusion.reindex(proteins.index).fillna("")
        t["result"] = np.where(~t.significant, RESULT_LABELS[2],
                               np.where(t.well_quantified, RESULT_LABELS[0], RESULT_LABELS[1]))
        rows.append(t)
    return pd.concat(rows, ignore_index=True)


def counts(table: pd.DataFrame) -> pd.DataFrame:
    """Per comparison: significant proteins, how many are well quantified (and in which
    condition they are higher), how many are biological exclusions, and how many remain."""
    out = []
    for cn in C.CONTRASTS:
        first, second = C.PAIRS[cn]
        t = table[table.comparison == C.LABEL[cn]]
        sig, wq = t.significant, t.significant & t.well_quantified
        excl = t.biological_exclusion != ""
        out.append({"comparison": C.LABEL[cn], "significant": int(sig.sum()),
                    "few measurements": int((sig & ~t.well_quantified).sum()),
                    "well quantified": int(wq.sum()),
                    "well quantified, higher in first condition": int((wq & (t.log2fc > 0)).sum()),
                    "well quantified, higher in second condition": int((wq & (t.log2fc < 0)).sum()),
                    "well quantified, biological exclusion": int((wq & excl).sum()),
                    "well quantified, not excluded": int((wq & ~excl).sum())})
    return pd.DataFrame(out).set_index("comparison")


def is_acyl_coa_synthetase(proteins: pd.DataFrame) -> pd.Series:
    return proteins.description.str.lower().str.contains("acyl[- ]coa synthetase", regex=True)


def tables(d) -> dict:
    """The tables written to output/tables/ (d: ns001.data.NS001)."""
    res = d.results.rename(columns={"protein_id": "protein_group", "gene_names": "gene_id"})
    sig = res[res.significant].sort_values(["comparison", "qvalue"], key=lambda c: c.map(
        {C.LABEL[cn]: k for k, cn in enumerate(C.CONTRASTS)}) if c.name == "comparison" else c)
    acs = res[res.protein_group.map(is_acyl_coa_synthetase(d.proteins))]
    shifts = pd.read_csv(C.STATISTICS / "normalisation_shifts.csv").set_index("sample")
    runs = d.meta.assign(proteins_measured=d.detected.sum().reindex(d.meta["sample"]).to_numpy(),
                         normalisation_shift=shifts.loc[d.meta["sample"], f"shift_{C.NORMALISATION}"].to_numpy())
    from . import figures as F          # the PCA scores of Figure 2d-f, for every run (figures imports this module)
    for name in ("input", *C.NORMALISATIONS):
        scores = F.pca(d, name)[0].reindex(d.meta["sample"])
        runs[f"pc1_{name}"] = scores[0].to_numpy(); runs[f"pc2_{name}"] = scores[1].to_numpy()
    return {"differential_abundance": res, "significant_proteins": sig,
            "summary": counts(d.results).reset_index(), "acyl_coa_synthetases": acs,
            "runs": runs.drop(columns="sample")}


# ----------------------------------------------------------------------------- tables for reading
EXCLUSION_CATEGORY = {   # the PI's reasons, in one wording
    "variant surface antigen": "Variant surface antigen", "invasion related gene": "Invasion-related",
    "invasion related genes": "Invasion-related", "exported protein": "Exported protein",
    "exported proteins": "Exported protein", "gametocyte gene": "Gametocyte protein",
    "gametocyte genes": "Gametocyte protein", "merozoite associated genes": "Merozoite-associated",
    "different stage related gene": "Other life-cycle stage"}


def exclusion_categories(rules: pd.DataFrame) -> dict:
    """PI rule -> short category (from the list's 'reason' column)."""
    return {r.rule: EXCLUSION_CATEGORY[r.reason.strip().lower()] for r in rules.itertuples()}


def _gene(names):
    return str(names).split(";")[0]


def _q(q):
    """Two significant figures; three where rounding would cross the q cut-off."""
    s = f"{q:#.2g}" if q >= 0.001 else f"{q:.1e}"
    return f"{q:.3g}" if q < C.Q_CUTOFF <= float(s) else s


def _fc(x):
    return f"{x:+.2f}".replace("-", "−")


def significant_table(d, rules: pd.DataFrame) -> pd.DataFrame:
    """Every significant protein, for reading: findings (well quantified, not excluded) first
    within each comparison, then by q."""
    cat = exclusion_categories(rules)
    t = d.results[d.results.significant].copy()
    t["finding"] = t.well_quantified & (t.biological_exclusion == "")
    t["order"] = t.comparison.map({C.LABEL[c]: k for k, c in enumerate(C.CONTRASTS)})
    t = t.sort_values(["order", "finding", "qvalue"], ascending=[True, False, True])
    return pd.DataFrame({
        "Comparison": t.comparison, "Protein": t.gene_names.map(_gene),
        "Description": t.description.str.split(";").str[0],
        "log₂FC": t.log2fc.map(_fc), "q": t.qvalue.map(_q),
        "Runs measured (WT / A / B)": [f"{a} / {b} / {c}" for a, b, c in zip(t.runs_WT, t.runs_A, t.runs_B)],
        "Well quantified": np.where(t.well_quantified, "yes", "no"),
        "Biological exclusion": t.biological_exclusion.map(
            lambda s: "; ".join(sorted({cat[r] for r in s.split("; ")})) if s else "–"),
    }).reset_index(drop=True)


def acs_table(d, protein_ids) -> pd.DataFrame:
    """The acyl-CoA synthetases, one column per protein: runs measured, peptides in each run (in
    run order) and all three comparisons (* significant)."""
    cols = {}
    for pid in protein_ids:
        r = d.results[d.results.protein_id == pid].set_index("comparison")
        pep = d.peptides_per_run.loc[pid]
        col = {"Runs measured (WT / A / B)": " / ".join(str(int(r[f"runs_{c}"].iloc[0])) for c in C.CONDITIONS),
               **{f"Peptides per run, {c}": ", ".join(f"{x:g}" for x in pep[d.runs(c)]) for c in C.CONDITIONS}}
        for cn in C.CONTRASTS:
            x = r.loc[C.LABEL[cn]]
            col[f"{C.LABEL[cn]}: log₂FC (q)"] = f"{_fc(x.log2fc)} ({_q(x.qvalue)}){' *' if x.significant else ''}"
        cols[_gene(r.gene_names.iloc[0])] = col
    table = pd.DataFrame(cols)
    return table


def html(table: pd.DataFrame, index: bool = False) -> str:
    """A table as plain HTML for the notebook (row labels only with index=True)."""
    return table.to_html(index=index, border=0, classes="ns001", escape=True)
