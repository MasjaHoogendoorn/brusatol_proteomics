#!/usr/bin/env python
"""Methodological control: Welch t-test on fully detected proteins.

For each contrast and normalisation, the universe is the proteins observed in all
5 runs of BOTH compared conditions, so no model has to handle a missing value.
On that universe an ordinary Welch two-sample t-test (no moderation, no prior, no
dropout model) is compared with pairwise proDA (primary) and three-condition proDA
(sensitivity). This is a control on the modelling, NOT a candidate criterion: its
q-values are corrected over the fully detected universe only and select nothing.

Inputs (read-only): results/two_by_two/input/matrix_{all,cc}.tsv, metadata.tsv,
results/two_by_two/proda/proda_{all,cc}_results.tsv, sensitivity/pairwise_proda_results.tsv.gz
Outputs: welch_control_summary.csv, welch_control_proteins.csv.gz
"""
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
RES = HERE.parents[2] / "results"
meta = pd.read_csv(RES / "two_by_two/input/metadata.tsv", sep="\t", dtype=str)
pw = pd.read_csv(HERE / "pairwise_proda_results.tsv.gz", sep="\t")
CONTRASTS = {"A_vs_WT": ("A", "WT"), "B_vs_WT": ("B", "WT"), "A_vs_B": ("A", "B")}
bh = stats.false_discovery_control

rows, per = [], []
for norm in ("all", "cc"):
    X = pd.read_csv(RES / f"two_by_two/input/matrix_{norm}.tsv", sep="\t", index_col=0)
    tc = pd.read_csv(RES / f"two_by_two/proda/proda_{norm}_results.tsv", sep="\t")
    for cn, (a, b) in CONTRASTS.items():
        ca = meta["sample"][meta.condition == a].tolist(); cb = meta["sample"][meta.condition == b].tolist()
        full = X[ca].notna().all(axis=1) & X[cb].notna().all(axis=1)
        xa, xb = X.loc[full, ca], X.loc[full, cb]
        w = stats.ttest_ind(xa, xb, axis=1, equal_var=False)
        d = pd.DataFrame({"protein_id": xa.index, "normalisation": norm, "contrast": cn,
                          "log2fc_welch": (xa.mean(axis=1) - xb.mean(axis=1)).values,
                          "se_welch": np.sqrt(xa.var(axis=1, ddof=1) / 5 + xb.var(axis=1, ddof=1) / 5).values,
                          "t_welch": w.statistic, "df_welch": w.df, "p_welch": w.pvalue})
        d["q_welch_fullset"] = bh(d.p_welch)
        p2 = pw[(pw.normalisation == norm) & (pw.contrast == cn)].set_index("protein_id")
        p3 = tc[tc.contrast == cn].set_index("protein_id")
        for tag, src in (("pairwise", p2), ("3cond", p3)):
            s = src.reindex(d.protein_id)
            d[f"log2fc_{tag}"] = s.log2fc.values; d[f"se_{tag}"] = s.se.values
            d[f"p_{tag}"] = s.pvalue.values; d[f"q_{tag}_delivered"] = s.qvalue.values
            d[f"q_{tag}_fullset"] = bh(s.pvalue.values)   # same universe as Welch
        per.append(d)
        r = {"normalisation": norm, "contrast": cn, "n_fully_detected": int(full.sum())}
        lw = -np.log10(d.p_welch)
        for tag in ("pairwise", "3cond"):
            r[f"spearman_logp_welch_vs_{tag}"] = stats.spearmanr(lw, -np.log10(d[f"p_{tag}"])).statistic
            r[f"median_se_ratio_{tag}_over_welch"] = np.median(d[f"se_{tag}"] / d.se_welch)
            r[f"median_log10p_diff_{tag}_minus_welch"] = np.median(-np.log10(d[f"p_{tag}"]) - lw)
            r[f"n_sig_{tag}_fullset_bh"] = int(((d[f"q_{tag}_fullset"] < .05) & (d[f"log2fc_{tag}"].abs() >= 1)).sum())
        r["n_sig_welch_fullset_bh"] = int(((d.q_welch_fullset < .05) & (d.log2fc_welch.abs() >= 1)).sum())
        r["n_p_below_0.001_welch"] = int((d.p_welch < 1e-3).sum())
        r["max_abs_dlog2fc_pairwise_vs_welch"] = float((d.log2fc_pairwise - d.log2fc_welch).abs().max())
        rows.append(r)

s = pd.DataFrame(rows)
s.to_csv(HERE / "welch_control_summary.csv", index=False)
pd.concat(per).to_csv(HERE / "welch_control_proteins.csv.gz", index=False)
with pd.option_context("display.width", 250, "display.max_columns", 30):
    print(s.round(3).T)
