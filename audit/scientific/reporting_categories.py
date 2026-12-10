#!/usr/bin/env python
"""Assign every protein x contrast to the agreed reporting categories, under the
three-condition design (existing fits) and the pairwise design (sensitivity/).
Primary normalisation cc, sensitivity all. Writes reporting_categories.csv."""
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; RES = HERE.parents[1] / "results"
pw = pd.read_csv(HERE / "sensitivity/pairwise_proda_results.tsv.gz", sep="\t", dtype={"protein_id": str})
out = []
for cn in ("A_vs_WT", "B_vs_WT", "A_vs_B"):
    m = pd.read_csv(HERE / f"master_{cn}.csv.gz", dtype={"protein_id": str}).set_index("protein_id")
    a, b = cn.split("_vs_")
    na, nb = m[f"n_detected_{a}"], m[f"n_detected_{b}"]
    pa = ((na == 0) & (nb >= 4)) | ((nb == 0) & (na >= 4))
    for design in ("three_condition", "pairwise"):
        if design == "three_condition":
            q = {k: m[f"q_{k}_proda"] for k in ("all", "cc")}; f = {k: m[f"log2fc_{k}_proda"] for k in ("all", "cc")}
        else:
            p = pw[pw.contrast == cn].set_index(["normalisation", "protein_id"])
            q = {k: p.loc[k].qvalue.reindex(m.index) for k in ("all", "cc")}
            f = {k: p.loc[k].log2fc.reindex(m.index) for k in ("all", "cc")}
        s = {k: (q[k] < .05) & (f[k].abs() >= 1) for k in ("all", "cc")}
        cov = m.min_detected_in_contrast >= 3
        same = np.sign(f["all"]) == np.sign(f["cc"])
        cat = np.select(
            [s["all"] & s["cc"] & same & cov,
             (s["all"] | s["cc"]) & cov,
             (s["all"] | s["cc"]) & ~cov,
             pa],
            ["1 normalisation-robust candidate", "2 normalisation-dependent significant",
             "3 significant, insufficient detection coverage", "4 presence/absence candidate"], "")
        d = pd.DataFrame({"contrast": cn, "design": design, "category": cat, "gene_names": m.gene_names,
                          "description": m.description, f"n_detected_{a}": na, f"n_detected_{b}": nb,
                          "log2fc_cc": f["cc"], "q_cc": q["cc"], "log2fc_all": f["all"], "q_all": q["all"],
                          "pi_excluded": m.pi_excluded, "pi_rule": m.pi_exclusion_rule,
                          "loo_n_of_15_sig_3cond_all": m.loo_n_of_15_significant_q_fc,
                          "loo_max_abs_dlog2fc_3cond_all": m.loo_max_abs_dlog2fc_vs_full})
        out.append(d[d.category != ""].reset_index())
o = pd.concat(out).rename(columns=lambda c: c.replace(f"n_detected_", "n_det_"))
o.to_csv(HERE / "reporting_categories.csv", index=False)
print(o.groupby(["design", "category", "contrast"]).size().unstack("contrast")[["A_vs_WT", "B_vs_WT", "A_vs_B"]].fillna(0).astype(int))
