#!/usr/bin/env python
"""Coverage assessment for the proDA robust definition. Reads master_<c>.csv.gz
(built by build_audit_tables.py from results/); fits nothing.
Writes coverage_assessment.csv: every protein significant under both proDA
normalisations (same direction, q<0.05, |log2FC|>=1), with its coverage tier."""
import numpy as np, pandas as pd
from pathlib import Path
HERE = Path(__file__).resolve().parent
rows = []
for cn in ["A_vs_WT", "B_vs_WT", "A_vs_B"]:
    m = pd.read_csv(HERE / f"master_{cn}.csv.gz", dtype={"protein_id": str})
    a, b = cn.split("_vs_")
    s = lambda k: (m[f"q_{k}"] < .05) & (m[f"log2fc_{k}"].abs() >= 1)
    hit = s("all_proda") & s("cc_proda") & (np.sign(m.log2fc_all_proda) == np.sign(m.log2fc_cc_proda))
    h = m[hit].copy()
    h.insert(0, "contrast", cn)
    h["passes_ge3of5"] = h.min_detected_in_contrast >= 3
    h["passes_ge4of5"] = h.min_detected_in_contrast >= 4
    h["coverage_tier"] = np.select([h.passes_ge4of5, h.passes_ge3of5], [">=4/5", "3/5"], "<3/5")
    runs = [c for c in m.columns if c.startswith("log2_") and (f"_{a}_" in c or f"_{b}_" in c)]
    for c, lab in ((a, a), (b, b)):
        cols = [r for r in runs if f"_{c}_" in r]
        h[f"observed_log2_{lab}"] = h[cols].apply(
            lambda r: " ".join("NA" if pd.isna(v) else f"{v:.1f}" for v in r), axis=1)
        h[f"median_observed_log2_{lab}"] = h[cols].median(axis=1, skipna=True).round(2)
    keep = ["contrast", "protein_id", "gene_names", "description", "coverage_tier",
            "passes_ge3of5", "passes_ge4of5", f"n_detected_{a}", f"n_detected_{b}",
            f"observed_log2_{a}", f"observed_log2_{b}", f"median_observed_log2_{a}",
            f"median_observed_log2_{b}", "log2fc_all_proda", "q_all_proda", "log2fc_cc_proda",
            "q_cc_proda", "log2fc_all_impute", "q_all_impute", "loo_n_of_15_significant_q_fc",
            "loo_max_abs_dlog2fc_vs_full", "log2fc_proda_normA_no008", "q_proda_normA_no008",
            "log2fc_proda_normB_no008", "q_proda_normB_no008", "pi_excluded", "pi_exclusion_rule"]
    h = h[keep].rename(columns={f"n_detected_{a}": "n_detected_first", f"n_detected_{b}": "n_detected_ref",
                                f"observed_log2_{a}": "observed_log2_first", f"observed_log2_{b}": "observed_log2_ref",
                                f"median_observed_log2_{a}": "median_obs_first", f"median_observed_log2_{b}": "median_obs_ref"})
    rows.append(h)
out = pd.concat(rows).sort_values(["contrast", "coverage_tier", "q_all_proda"])
out.to_csv(HERE / "coverage_assessment.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
for cn, g in out.groupby("contrast", sort=False):
    print("==", cn, "none:", len(g), ">=3/5:", int(g.passes_ge3of5.sum()), ">=4/5:", int(g.passes_ge4of5.sum()))
    print(g.drop(columns=["contrast", "pi_exclusion_rule", "passes_ge3of5", "passes_ge4of5"]).round(3).to_string(index=False))
