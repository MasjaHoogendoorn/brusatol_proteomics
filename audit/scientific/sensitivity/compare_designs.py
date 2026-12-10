#!/usr/bin/env python
"""Compare pairwise proDA fits (pairwise_proda.R) with the existing 3-condition
fits (results/two_by_two/proda/proda_{all,cc}_*.tsv), and evaluate the df
question by recomputing p-values from the existing t-statistics with proDA's own
feature-level df (no refit). Writes design_comparison_*.csv."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from scipy.stats import false_discovery_control as bh
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[2]; RES = ROOT / "results"
pw = pd.read_csv(HERE / "pairwise_proda_results.tsv.gz", sep="\t", dtype={"protein_id": str})
three = []
for norm in ("all", "cc"):
    r = pd.read_csv(RES / f"two_by_two/proda/proda_{norm}_results.tsv", sep="\t", dtype={"protein_id": str})
    f = pd.read_csv(RES / f"two_by_two/proda/proda_{norm}_features.tsv", sep="\t", dtype={"protein_id": str})
    r = r.merge(f[["protein_id", "df"]].rename(columns={"df": "feature_df"}), on="protein_id")
    r["normalisation"] = norm
    three.append(r)
three = pd.concat(three)
cov = pd.concat([pd.read_csv(HERE.parent / f"master_{c}.csv.gz", dtype={"protein_id": str})
                 .assign(contrast=c)[["protein_id", "contrast", "min_detected_in_contrast", "gene_names",
                                      "pi_excluded"]] for c in ("A_vs_WT", "B_vs_WT", "A_vs_B")])
m = three.merge(pw, on=["protein_id", "contrast", "normalisation"], suffixes=("_3c", "_pw")).merge(
    cov, on=["protein_id", "contrast"])
sig = lambda q, fc: (q < .05) & (fc.abs() >= 1)
# (a) 3-condition t with feature df  (b) pairwise t with 12 df: isolates df from SE/FC
m["p_3c_featuredf"] = 2 * stats.t.sf(m.t_statistic.abs(), m.feature_df_3c)
m["t_pw"] = m.log2fc_pw / m.se_pw
m["p_pw_df12"] = 2 * stats.t.sf(m.t_pw.abs(), 12)
for col, qcol in (("p_3c_featuredf", "q_3c_featuredf"), ("p_pw_df12", "q_pw_df12")):
    m[qcol] = m.groupby(["normalisation", "contrast"])[col].transform(lambda p: bh(p.to_numpy()))
rows = []
for (norm, cn), g in m.groupby(["normalisation", "contrast"]):
    s3 = sig(g.qvalue_3c, g.log2fc_3c); sp = sig(g.qvalue_pw, g.log2fc_pw)
    full = g.min_detected_in_contrast >= 3
    rows.append(dict(normalisation=norm, contrast=cn,
        sig_3condition=int(s3.sum()), sig_pairwise=int(sp.sum()), shared=int((s3 & sp).sum()),
        sig_3c_with_feature_df=int(sig(g.q_3c_featuredf, g.log2fc_3c).sum()),
        sig_pairwise_if_df12=int(sig(g.q_pw_df12, g.log2fc_pw).sum()),
        df_test_3c=int(g["df"].iloc[0]), df_test_pw=int(g.df_test.iloc[0]),
        median_feature_df_3c=round(g.feature_df_3c.median(), 2), median_feature_df_pw=round(g.feature_df_pw.median(), 2),
        median_se_3c=round(g.se_3c.median(), 3), median_se_pw=round(g.se_pw.median(), 3),
        median_se_ratio_pw_over_3c_cov3=round((g.se_pw / g.se_3c)[full].median(), 3),
        pearson_log2fc_cov3=round(np.corrcoef(g.log2fc_3c[full], g.log2fc_pw[full])[0, 1], 4),
        median_abs_dlog2fc_cov3=round((g.log2fc_pw - g.log2fc_3c)[full].abs().median(), 4),
        min_q_pairwise=float(g.qvalue_pw.min())))
summ = pd.DataFrame(rows)
summ.to_csv(HERE / "design_comparison_summary.csv", index=False)
# the robust candidates under each design
cand = []
for design, q, fc in (("3condition", "qvalue_3c", "log2fc_3c"), ("pairwise", "qvalue_pw", "log2fc_pw")):
    w = m.pivot_table(index=["protein_id", "contrast"], columns="normalisation", values=[q, fc])
    ok = ((w[q]["all"] < .05) & (w[q]["cc"] < .05) & (w[fc]["all"].abs() >= 1) & (w[fc]["cc"].abs() >= 1)
          & (np.sign(w[fc]["all"]) == np.sign(w[fc]["cc"])))
    ok = ok[ok].reset_index()[["protein_id", "contrast"]].assign(design=design)
    cand.append(ok)
cand = pd.concat(cand).merge(cov, on=["protein_id", "contrast"])
cand = cand[cand.min_detected_in_contrast >= 3]
cand.to_csv(HERE / "design_comparison_candidates.csv", index=False)
keep = ["protein_id", "contrast", "normalisation", "gene_names", "min_detected_in_contrast", "log2fc_3c", "se_3c",
        "qvalue_3c", "log2fc_pw", "se_pw", "qvalue_pw", "pvalue_pw", "feature_df_3c", "q_3c_featuredf", "q_pw_df12"]
ids = set(cand.protein_id) | set(m.protein_id[sig(m.qvalue_pw, m.log2fc_pw)])
m[m.protein_id.isin(ids)][keep].sort_values(["contrast", "normalisation", "qvalue_3c"]).to_csv(
    HERE / "design_comparison_proteins.csv", index=False)
fi = pd.read_csv(HERE / "pairwise_proda_fitinfo.tsv", sep="\t")
pd.set_option("display.width", 250)
print(summ.to_string(index=False)); print(fi.round(3).to_string(index=False))
print(cand.groupby(["design", "contrast"]).size())
print(m[m.protein_id.isin(ids) & (m.contrast == "A_vs_WT") & (m.min_detected_in_contrast >= 3)][keep].round(4).head(24).to_string(index=False))
