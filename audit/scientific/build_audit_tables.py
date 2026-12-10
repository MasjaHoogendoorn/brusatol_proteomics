#!/usr/bin/env python
"""Build the scientific-audit tables from existing pipeline outputs.

Reads only files under ../../results (and nothing else). Writes only into this
directory. Fits nothing: every statistic is copied from the stage that produced
it; this script only recombines, counts and cross-tabulates.

Run:  ~/miniforge3/envs/proteoflux-qc/bin/python build_audit_tables.py
"""
from __future__ import annotations

import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE.parent.parent / "results"
CONTRASTS = ["A_vs_WT", "B_vs_WT", "A_vs_B"]
Q, FC = 0.05, 1.0          # config.yaml: qvalue_threshold, log2fc_threshold
SAMPLES = [f"{i:03d}" for i in range(1, 16)]
COND = {s: ("WT" if i < 5 else "A" if i < 10 else "B") for i, s in enumerate(SAMPLES)}

# --------------------------------------------------------------------------- load
tbt = pd.read_csv(RES / "two_by_two/integrated_per_protein.csv.gz", dtype={"protein_id": str})
dif = pd.read_csv(RES / "differential/integrated_results.csv.gz", dtype={"protein_id": str})
cf = pd.read_csv(RES / "filtering/contrast/integrated_results.csv.gz", dtype={"protein_id": str})
refit = pd.read_csv(RES / "filtering/refit/refit_long.csv.gz", dtype={"protein_id": str})
matA = pd.read_csv(RES / "differential/input/matrix_A_proteoflux.tsv", sep="\t",
                   dtype={"protein_id": str}).set_index("protein_id")
matA.columns = [c[:3] for c in matA.columns]

loo = {}
for f in sorted(glob.glob(str(RES / "differential/loo/proda_loo_*_results.tsv"))):
    s = Path(f).name.split("_")[2]
    loo[s] = pd.read_csv(f, sep="\t", dtype={"protein_id": str}).set_index(["protein_id", "contrast"])
assert len(loo) == 15, len(loo)


def sig(q, fc=None):
    q = np.asarray(q, float)
    out = np.isfinite(q) & (q < Q)
    if fc is not None:
        out &= np.abs(np.asarray(fc, float)) >= FC
    return out


# ------------------------------------------------------------- per-contrast master
masters = {}
for cn in CONTRASTS:
    t = tbt[tbt.contrast == cn].set_index("protein_id")
    d = dif[dif.contrast == cn].set_index("protein_id").reindex(t.index)
    c = cf.set_index("protein_id").reindex(t.index)
    m = pd.DataFrame(index=t.index)
    m["gene_names"] = t.gene_names
    m["description"] = t.description
    for k in ("WT", "A", "B"):
        m[f"n_detected_{k}"] = t[f"observed_{k}"]
    a, b = cn.split("_vs_")
    m["min_detected_in_contrast"] = np.minimum(t[f"observed_{a}"], t[f"observed_{b}"])
    m["evidence_class"] = t.evidence
    m["passes_contrast_coverage_ge3of5"] = t.passes_contrast_coverage
    m["pi_excluded"] = t.biologically_excluded
    m["pi_exclusion_rule"] = t.exclusion_rules
    # observed abundances: original (ProteoFlux median_equalization) log2, NA = not detected
    obs = matA.reindex(t.index)
    for s in SAMPLES:
        m[f"log2_{COND[s]}_{s}"] = obs[s]
    # four 2x2 cells (stage 7), all 3582 tested, BH over 3582 per contrast
    for k in ("all_impute", "cc_impute", "all_proda", "cc_proda"):
        m[f"log2fc_{k}"] = t[f"log2fc_{k}"]
        m[f"q_{k}"] = t[f"q_{k}"]
        m[f"estimable_{k}"] = t[f"estimable_{k}"]
    # stage 3 sample-008 sensitivity fits
    for k in ("normA_no008", "normB_no008"):
        m[f"log2fc_proda_{k}"] = d[f"proda_{k}_log2fc"]
        m[f"q_proda_{k}"] = d[f"proda_{k}_qvalue"]
    m["n_of_4_stage3_proda_fits_q005"] = d.n_proda_significant
    # stage 4b refit (pairwise, filtered BEFORE normalisation/imputation/limma)
    for strat in ("coverage", "combined"):
        r = refit[(refit.contrast == cn) & (refit.strategy == strat)].set_index("protein_id")
        m[f"log2fc_refit_{strat}"] = r.log2fc_refit.reindex(t.index)
        m[f"q_refit_{strat}"] = r.q_refit.reindex(t.index)
    # leave-one-out (stage 3, original normalisation, proDA)
    full_fc = m.log2fc_all_proda
    loo_sig = np.zeros(len(m), int)
    loo_dfc = np.zeros(len(m))
    for s, L in loo.items():
        x = L.xs(cn, level="contrast").reindex(t.index)
        loo_sig += sig(x.qvalue, x.log2fc)
        loo_dfc = np.fmax(loo_dfc, np.abs(x.log2fc.to_numpy() - full_fc.to_numpy()))
    m["loo_n_of_15_significant_q_fc"] = loo_sig
    m["loo_max_abs_dlog2fc_vs_full"] = loo_dfc
    # direction agreement among all point estimates available
    fcols = ["log2fc_all_impute", "log2fc_cc_impute", "log2fc_all_proda", "log2fc_cc_proda",
             "log2fc_proda_normA_no008", "log2fc_proda_normB_no008"]
    F = m[fcols].to_numpy(float)
    with np.errstate(invalid="ignore"):
        sg = np.sign(F)
    m["direction_agreement_all_estimates"] = [
        "consistent" if len(set(r[np.isfinite(r) & (r != 0)])) <= 1 else "mixed" for r in sg]
    m["proda_direction"] = np.where(m.log2fc_all_proda < 0, f"higher in {b}", f"higher in {a}")
    masters[cn] = m

# ------------------------------------------------------------- hit definitions
DEFS = {}


def add(key, label, criteria, config, source, fn):
    DEFS[key] = dict(label=label, criteria=criteria, config=config, source=source, fn=fn)


add("D1_report03_3of4", "~10 (report 03 / README / M5)",
    "q<0.05 (no FC threshold) in >=3 of the 4 stage-3 proDA fits "
    "(normA all15, normA no008, normB all15, normB no008); no coverage filter",
    "proDA, original and shared-set normalisation, with/without run 008; BH over 3582 each",
    "results/differential/integrated_results.csv.gz :: n_proda_significant (03_differential.py L205)",
    lambda m: m.n_of_4_stage3_proda_fits_q005 >= 3)
add("D2_all_proda", "18 (method_comparison panel C; 2x2 all·proDA)",
    "all·proDA q<0.05 and |log2FC|>=1; all 3582 tested; no filter",
    "proDA on original normalisation, 15 runs, BH over 3582",
    "two_by_two/integrated_per_protein.csv.gz :: q_all_proda (pfxfig.cmp_sig_sets)",
    lambda m: pd.Series(sig(m.q_all_proda, m.log2fc_all_proda), m.index))
add("D3_methodcmp_all3", "16 (method_comparison UpSet 'all three')",
    "q<0.05 and |log2FC|>=1 in each of all·impute, cc·impute, all·proDA; unfiltered; "
    "direction not required",
    "intersection of three fits, each BH over its own estimable set (3574/3574/3582 for A vs WT)",
    "pfxfig.cmp_sig_sets + cmp_intersections (08_method_comparison.py)",
    lambda m: pd.Series(sig(m.q_all_impute, m.log2fc_all_impute) & m.estimable_all_impute.to_numpy()
                        & sig(m.q_cc_impute, m.log2fc_cc_impute) & m.estimable_cc_impute.to_numpy()
                        & sig(m.q_all_proda, m.log2fc_all_proda), m.index))
add("D4_conclusion", "17 (conclusion figure)",
    "contrast-specific >=3/5 coverage (descriptive, after fitting) AND q<0.05,|log2FC|>=1 in "
    "both all·impute and all·proDA; q-values from the unfiltered fits",
    "subset display of two unfiltered fits",
    "10_conclusion.py / pfxfig.conclusion_figure; results/conclusion/agreed_<c>.csv",
    lambda m: m.passes_contrast_coverage_ge3of5
    & pd.Series(sig(m.q_all_impute, m.log2fc_all_impute) & sig(m.q_all_proda, m.log2fc_all_proda), m.index))
add("D5_presentation5", "6 (presentation slide, 'all five')",
    "q<0.05,|log2FC|>=1 and same direction in: all·impute unfiltered; all·impute and cc·impute "
    "each after descriptive coverage + PI exclusion; all·proDA and cc·proDA unfiltered",
    "intersection of 4 fits, two of them shown on a coverage+PI-filtered subset",
    "11_presentation_overlap.py; results/presentation/overlap_five_<c>.csv",
    None)  # computed below
add("D6_2x2_robust", "16 robust (2x2; 10 / 1 / 5 per contrast)",
    "q<0.05 in all four 2x2 cells, same direction in all four, min |log2FC|>=1, "
    "contrast-specific >=3/5 coverage; PI list annotates only",
    "intersection of 4 fits (all/cc x impute/proDA), each BH over 3582",
    "07b_two_by_two_compare.py L231; results/two_by_two/robust_proteins.csv",
    None)  # read from the 2x2 table below
add("D7_S6_refit_coverage", "S6 refit, coverage (15 / 14 / 25)",
    "pairwise ProteoFlux refit (10 runs) after removing proteins failing >=3/5 in both "
    "conditions BEFORE normalisation/imputation/limma; q<0.05 (BH over filtered set)",
    "lc_conmed + limma, pairwise, filtered-before-fit",
    "04b_contrast_filtering.py / pf_refit.py; filtering/refit/refit_long.csv.gz",
    lambda m: pd.Series(sig(m.q_refit_coverage), m.index))
add("D8_proposed_proda_both_norms", "PROPOSED (audit): proDA under both normalisations",
    "q<0.05 and |log2FC|>=1 in BOTH all·proDA and cc·proDA, same direction, contrast-specific "
    ">=3/5 coverage (annotation-level, after fitting); PI list annotates only",
    "two proDA fits (original and complete-case reference), each BH over 3582",
    "this audit (build_audit_tables.py); identical to D6 on this dataset",
    lambda m: pd.Series(sig(m.q_all_proda, m.log2fc_all_proda) & sig(m.q_cc_proda, m.log2fc_cc_proda)
                        & (np.sign(m.log2fc_all_proda) == np.sign(m.log2fc_cc_proda)).to_numpy()
                        & m.passes_contrast_coverage_ge3of5.to_numpy(), m.index))

memb = {}
for cn, m in masters.items():
    t = tbt[tbt.contrast == cn].set_index("protein_id")
    cols = {}
    for k, D in DEFS.items():
        if k == "D5_presentation5":
            keep = (m.passes_contrast_coverage_ge3of5 & ~m.pi_excluded).to_numpy()
            parts = [sig(m.q_all_impute, m.log2fc_all_impute) & m.estimable_all_impute.to_numpy(),
                     keep & sig(m.q_all_impute, m.log2fc_all_impute),
                     keep & sig(m.q_cc_impute, m.log2fc_cc_impute),
                     sig(m.q_all_proda, m.log2fc_all_proda),
                     sig(m.q_cc_proda, m.log2fc_cc_proda)]
            F = m[["log2fc_all_impute", "log2fc_cc_impute", "log2fc_all_proda", "log2fc_cc_proda"]].to_numpy()
            same = (np.sign(F) == np.sign(F[:, [0]])).all(axis=1)
            v = pd.Series(np.logical_and.reduce(parts) & same, m.index)
        elif k == "D6_2x2_robust":
            v = t.robust.astype(bool)
        else:
            v = D["fn"](m).astype(bool)
        cols[k] = v
        m[f"in_{k}"] = v
    memb[cn] = pd.DataFrame(cols)

# ------------------------------------------- verify against the pipeline's own files
checks = {}
pres = {cn: set(pd.read_csv(RES / f"presentation/overlap_five_{cn}.csv", dtype=str).protein_id)
        for cn in CONTRASTS}
concl = {cn: set(pd.read_csv(RES / f"conclusion/agreed_{cn}.csv", dtype=str).protein_id)
         for cn in CONTRASTS}
rob = pd.read_csv(RES / "two_by_two/robust_proteins.csv", dtype=str)
for cn in CONTRASTS:
    M = memb[cn]
    checks[f"{cn}: D5 == presentation/overlap_five csv"] = set(M.index[M.D5_presentation5]) == pres[cn]
    checks[f"{cn}: D4 == conclusion/agreed csv"] = set(M.index[M.D4_conclusion]) == concl[cn]
    checks[f"{cn}: D6 == two_by_two/robust_proteins.csv"] = (
        set(M.index[M.D6_2x2_robust]) == set(rob.protein_id[rob.contrast == cn]))
    checks[f"{cn}: D7 == integrated significant_refit_coverage"] = (
        set(M.index[M.D7_S6_refit_coverage])
        == set(cf.protein_id[cf[f"significant_refit_coverage_{cn}"].astype(bool)]))
(HERE / "verification.json").write_text(json.dumps(checks, indent=2))
print("verification:", all(checks.values()))
for k, v in checks.items():
    if not v:
        print("  FAILED", k)

# ---------------------------------------------- hit-definition comparison table
rows = []
for cn in CONTRASTS:
    M, m = memb[cn], masters[cn]
    for k, D in DEFS.items():
        ids = list(M.index[M[k]])
        sub = m.loc[ids]
        row = dict(contrast=cn, definition=k, label=D["label"], n=len(ids),
                   criteria=D["criteria"], statistical_configuration=D["config"],
                   source=D["source"],
                   n_higher_in_reference=int((sub.log2fc_all_proda < 0).sum()),
                   n_pi_excluded=int(sub.pi_excluded.sum()),
                   n_fail_contrast_coverage=int((~sub.passes_contrast_coverage_ge3of5).sum()),
                   min_detected_range=(f"{int(sub.min_detected_in_contrast.min())}-"
                                       f"{int(sub.min_detected_in_contrast.max())}" if len(sub) else ""))
        for k2 in DEFS:
            row[f"shared_with_{k2}"] = int((M[k] & M[k2]).sum())
        row["protein_ids"] = ";".join(ids)
        row["genes"] = " | ".join(sub.gene_names.astype(str))
        rows.append(row)
hd = pd.DataFrame(rows)
hd.to_csv(HERE / "hit_definition_comparison.csv", index=False)

# ------------------------------------------------- proDA configuration table
fits = {"all_proda (= stage3 normA_all15)": ("q_all_proda", "log2fc_all_proda"),
        "cc_proda (~ stage3 normB_all15)": ("q_cc_proda", "log2fc_cc_proda"),
        "normA_no008": ("q_proda_normA_no008", "log2fc_proda_normA_no008"),
        "normB_no008": ("q_proda_normB_no008", "log2fc_proda_normB_no008")}
pr = []
for cn in CONTRASTS:
    m = masters[cn]
    ref = set(m.index[sig(m.q_all_proda, m.log2fc_all_proda)])
    for name, (qc, fc) in fits.items():
        sq = sig(m[qc]); sf = sig(m[qc], m[fc])
        hits = m[sf]
        S = set(hits.index)
        pr.append(dict(
            contrast=cn, fit=name, n_tested=int(np.isfinite(m[qc]).sum()),
            n_q005=int(sq.sum()), n_q005_fc1=int(sf.sum()),
            hits_both_ge3=int((hits.min_detected_in_contrast >= 3).sum()),
            hits_weaker_1_2=int(hits.min_detected_in_contrast.between(1, 2).sum()),
            hits_one_zero=int((hits.min_detected_in_contrast == 0).sum()),
            hits_pass_contrast_coverage=int(hits.passes_contrast_coverage_ge3of5.sum()),
            hits_higher_in_reference=int((hits[fc] < 0).sum()),
            hits_higher_in_first=int((hits[fc] > 0).sum()),
            shared_with_all_proda=len(S & ref),
            jaccard_with_all_proda=round(len(S & ref) / len(S | ref), 3) if S | ref else np.nan,
            median_se_ratio_note="",
        ))
    # LOO summary for the reference fit
    h = m[sig(m.q_all_proda, m.log2fc_all_proda)]
    pr.append(dict(contrast=cn, fit="LOO x15 normA proDA - stability of all_proda hits",
                   n_tested=3582, n_q005_fc1=len(h),
                   loo_hits_sig_in_15_of_15=int((h.loo_n_of_15_significant_q_fc == 15).sum()),
                   loo_hits_sig_in_ge12_of_15=int((h.loo_n_of_15_significant_q_fc >= 12).sum()),
                   loo_hits_min_n_of_15=int(h.loo_n_of_15_significant_q_fc.min()) if len(h) else np.nan,
                   loo_hits_max_abs_dlog2fc=round(float(h.loo_max_abs_dlog2fc_vs_full.max()), 3) if len(h) else np.nan,
                   loo_any_fit_new_hits=int(((m.loo_n_of_15_significant_q_fc > 0)
                                             & ~sig(m.q_all_proda, m.log2fc_all_proda)).sum())))
pd.DataFrame(pr).drop(columns="median_se_ratio_note").to_csv(HERE / "proda_configurations.csv", index=False)

# ---------------------------------------------------- sensitivity flags + write
for cn, m in masters.items():
    M = memb[cn]
    n_def = M.drop(columns=["D7_S6_refit_coverage", "D8_proposed_proda_both_norms"]).sum(axis=1)
    m["n_of_6_hit_definitions_D1_D6"] = n_def
    sa = sig(m.q_all_proda, m.log2fc_all_proda); sc = sig(m.q_cc_proda, m.log2fc_cc_proda)
    si = sig(m.q_all_impute, m.log2fc_all_impute)
    flags = []
    for i, pid in enumerate(m.index):
        f = []
        if si[i] and not (sa[i] or sc[i]):
            f.append("model: limma-impute only")
        if sa[i] != sc[i]:
            f.append("normalisation: proDA all vs cc disagree")
        if (sa[i] or sc[i]) and m.pi_excluded.iat[i]:
            f.append("PI exclusion removes a proDA hit")
        if sa[i] and m.loo_n_of_15_significant_q_fc.iat[i] < 12:
            f.append("LOO: significant in <12 of 15")
        if (sa[i] or sc[i]) and not m.passes_contrast_coverage_ge3of5.iat[i]:
            f.append("coverage: proDA hit fails >=3/5")
        if np.sign(m.log2fc_all_proda.iat[i]) != np.sign(m.log2fc_cc_proda.iat[i]) and (sa[i] or sc[i]):
            f.append("sign flips with normalisation")
        flags.append("; ".join(f))
    m["sensitivity_flags"] = flags
    m = m.sort_values(["n_of_6_hit_definitions_D1_D6", "q_all_proda"], ascending=[False, True])
    m.reset_index().to_csv(HERE / f"master_{cn}.csv.gz", index=False)
    # small readable extract: anything in any definition
    any_def = m[[c for c in m.columns if c.startswith("in_")]].any(axis=1)
    keep = [c for c in m.columns if not c.startswith("log2_")]
    m.loc[any_def, keep].reset_index().to_csv(HERE / f"master_{cn}_hits_only.csv", index=False)
    print(cn, "master rows", len(m), "in any definition", int(any_def.sum()))
print(hd[["contrast", "definition", "n"]].to_string(index=False))
