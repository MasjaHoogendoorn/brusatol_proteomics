#!/usr/bin/env python
"""Final reporting categories under the agreed PRIMARY model: pairwise proDA,
common-reference (cc) normalisation, original normalisation (all) as sensitivity.

Categories, assigned in this priority order per protein x contrast:
  1 robust             pairwise q<0.05 and |log2FC|>=1 under BOTH normalisations,
                       same direction, >=3/5 detected in both conditions
  2 norm-dependent     same, but under one normalisation only (>=3/5)
  3 sparse             pairwise q<0.05 and |log2FC|>=1 under either normalisation,
                       <3/5 detected in at least one condition
  4 exploratory        not significant under the primary model, but |log2FC|>=1 in
                       the same direction under both pairwise normalisations, >=3/5,
                       AND robust under the three-condition sensitivity design
                       (q<0.05, |log2FC|>=1, both normalisations, same direction)
  5 presence/absence   0/5 detected in one condition and >=4/5 in the other;
                       descriptive, no test
Annotations (never criteria): pairwise leave-one-out (10 refits per contrast and
normalisation), Welch p on fully detected proteins, peptides per run, PI list.

Outputs: final_categories.csv, final_candidate_table.csv, acyl_coa_synthetases.csv
"""
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad

HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; SENS = HERE / "sensitivity"
CONTRASTS = ("A_vs_WT", "B_vs_WT", "A_vs_B")
NORMS = ("cc", "all")
pw = pd.read_csv(SENS / "pairwise_proda_results.tsv.gz", sep="\t")
loo = pd.concat([pd.read_csv(SENS / f"pairwise_loo_results_{c}.tsv.gz", sep="\t")
                 for c in ("A_vs_WT", "B_vs_WT", "A_vs_B")], ignore_index=True)
welch = pd.read_csv(SENS / "welch_control_proteins.csv.gz")

# peptides per run from the ProteoFlux peptide table (uns['peptides']), read-only
h5 = ad.read_h5ad(next(ROOT.glob("*_NS001_proteoflux_results.h5ad")), backed="r")
pep = h5.uns["peptides"]
det = pd.DataFrame(np.asarray(pep["raw"]), columns=pep["cols"]).notna()
det["protein_id"] = pep["protein_index"]
pep_per_run = det.groupby("protein_id").sum()          # detected peptides per run
cond_runs = {c: [s for s in pep["cols"] if int(s[:3]) in r]
             for c, r in {"WT": range(1, 6), "A": range(6, 11), "B": range(11, 16)}.items()}
precursors = h5.var["PRECURSORS_USED"]

out = []
for cn in CONTRASTS:
    a, b = cn.split("_vs_")
    m = pd.read_csv(HERE / f"master_{cn}.csv.gz").set_index("protein_id")
    na, nb = m[f"n_detected_{a}"], m[f"n_detected_{b}"]
    cov = m.min_detected_in_contrast >= 3
    p = pw[pw.contrast == cn].set_index(["normalisation", "protein_id"])
    f = {k: p.loc[k].log2fc.reindex(m.index) for k in NORMS}
    q = {k: p.loc[k].qvalue.reindex(m.index) for k in NORMS}
    pv = {k: p.loc[k].pvalue.reindex(m.index) for k in NORMS}
    sig = {k: (q[k] < .05) & (f[k].abs() >= 1) for k in NORMS}
    same = np.sign(f["cc"]) == np.sign(f["all"])
    big_both = (f["cc"].abs() >= 1) & (f["all"].abs() >= 1) & same
    s3 = {k: (m[f"q_{k}_proda"] < .05) & (m[f"log2fc_{k}_proda"].abs() >= 1) for k in NORMS}
    robust3 = s3["cc"] & s3["all"] & (np.sign(m.log2fc_cc_proda) == np.sign(m.log2fc_all_proda)) & cov
    pa = ((na == 0) & (nb >= 4)) | ((nb == 0) & (na >= 4))
    cat = np.select(
        [sig["cc"] & sig["all"] & same & cov,
         (sig["cc"] | sig["all"]) & cov,
         (sig["cc"] | sig["all"]) & ~cov,
         big_both & cov & robust3,
         pa],
        ["1 robust", "2 normalisation-dependent", "3 sparse", "4 exploratory", "5 presence/absence"], "")
    d = pd.DataFrame({"contrast": cn, "category": cat, "gene_names": m.gene_names,
                      "description": m.description, "n_det_first": na, "n_det_second": nb,
                      "log2fc_cc": f["cc"], "q_cc": q["cc"], "p_cc": pv["cc"],
                      "log2fc_all": f["all"], "q_all": q["all"], "p_all": pv["all"],
                      "q_3cond_cc": m.q_cc_proda, "q_3cond_all": m.q_all_proda,
                      "pi_excluded": m.pi_excluded, "pi_rule": m.pi_exclusion_rule})
    for k in NORMS:   # pairwise leave-one-out, the primary model's own stability
        L = loo[(loo.contrast == cn) & (loo.normalisation == k)]
        full = f[k].rename("full")
        L = L.join(full, on="protein_id")
        L["sig"] = (L.qvalue < .05) & (L.log2fc.abs() >= 1)
        L["keeps_effect"] = (L.log2fc.abs() >= 1) & (np.sign(L.log2fc) == np.sign(L.full))
        L["dfc"] = (L.log2fc - L.full).abs()
        g = L.groupby("protein_id")
        d[f"loo_{k}_n_sig_of_10"] = g.sig.sum().reindex(m.index)
        d[f"loo_{k}_n_keeps_effect_of_10"] = g.keeps_effect.sum().reindex(m.index)
        d[f"loo_{k}_max_abs_dlog2fc"] = g.dfc.max().reindex(m.index)
        d[f"loo_{k}_max_p"] = g.pvalue.max().reindex(m.index)
    w = welch[(welch.contrast == cn) & (welch.normalisation == "cc")].set_index("protein_id")
    d["p_welch_cc_fully_detected"] = w.p_welch.reindex(m.index)
    pr = pep_per_run.reindex(m.index)
    d[f"median_peptides_per_run_{a}"] = pr[cond_runs[a]].median(axis=1)
    d[f"median_peptides_per_run_{b}"] = pr[cond_runs[b]].median(axis=1)
    d["precursors_used"] = precursors.reindex(m.index)
    d = d.rename(columns={"n_det_first": f"n_det_{a}", "n_det_second": f"n_det_{b}"})
    out.append(d.reset_index())

allc = pd.concat(out, ignore_index=True)
allc.to_csv(HERE / "final_categories_all_proteins.csv.gz", index=False)
cats = allc[allc.category != ""]
cats.to_csv(HERE / "final_categories.csv", index=False)
print(cats.groupby(["category", "contrast"]).size().unstack("contrast")
      .reindex(columns=list(CONTRASTS)).fillna(0).astype(int))

# Concise candidate table: A vs B robust + A vs WT exploratory
tab = cats[((cats.contrast == "A_vs_B") & (cats.category == "1 robust")) |
           ((cats.contrast == "A_vs_WT") & (cats.category == "4 exploratory"))].copy()
tab.to_csv(HERE / "final_candidate_table.csv", index=False)

# The acyl-CoA synthetase family, all contrasts, primary model
acs = allc[allc.description.astype(str).str.contains("cyl-?\\s?CoA synthetase", case=False, regex=True)]
acs.to_csv(HERE / "acyl_coa_synthetases.csv", index=False)
print(acs[["protein_id", "contrast", "category", "log2fc_cc", "q_cc", "n_det_A", "n_det_B", "n_det_WT"]]
      .round(3).to_string())
