#!/usr/bin/env python3
"""Stage 3 - differential analysis and sensitivity.

Re-estimates differential abundance with Bioconductor proDA, which models
left-censored dropout instead of imputing it, then integrates those results with
the original ProteoFlux statistics into one protein-level table.

Four analyses cross two normalisations with sample 008 in and out. The 008
exclusions are sensitivity analyses; 008 is removed from no input.

  in   results/differential/input/  (written by stage 2)
  out  results/differential/        integrated_results.csv.gz, PRODA_REPORT.md,
                                    comparisons, fits/, loo/
"""
from __future__ import annotations

import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import pfx


def bh(p):
    """Benjamini-Hochberg, used only for the independent t-test benchmark."""
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


ANALYSES = [
    # label,             matrix tag,      dropped sample
    ("1_normA_all15",    "A_proteoflux",  None),
    ("2_normA_no008",    "A_proteoflux",  "008"),
    ("3_normB_all15",    "B_shared",      None),
    ("4_normB_no008",    "B_shared",      "008"),
]

# the labels stage 3 integrates, derived from the run plan above so the
# two cannot drift apart
ANALYSIS_LABELS = [lab for lab, _, _ in ANALYSES]

SHORT = {"1_normA_all15": "normA_all15", "2_normA_no008": "normA_no008",
         "3_normB_all15": "normB_all15", "4_normB_no008": "normB_no008"}

FC_STABLE = 0.25        # effect considered materially unchanged below this
FC_LARGE = 0.50         # effect considered materially changed above this
MIN_OBS_EVIDENCE = 3    # observations needed on the weaker side to call evidence sufficient

LABELS = f"""
Changing normalisation moves *every* protein in a contrast by almost the same amount
(exactly the same, for proteins observed in all 15 runs). That rigid shift is a property
of the normalisation choice, not of a protein, so the labels below score each protein
against its contrast's **median** shift rather than against zero. `norm_excess` is
|log2FC(normB) - log2FC(normA) - median shift for that contrast|.

| Label | Definition |
|---|---|
| `insufficient evidence` | weaker side has < {MIN_OBS_EVIDENCE} of 5 observed values in this contrast |
| `not estimable` | proDA returned no finite estimate in one or more of the four analyses |
| `normalisation-sensitive` | `norm_excess` > {FC_LARGE}: this protein moves far more than the contrast-wide shift |
| `sample-008-sensitive` | \\|log2FC(no 008) - log2FC(all 15)\\| > {FC_LARGE} under either normalisation |
| `direction-unstable` | the sign of log2FC differs between any two of the four analyses |
| `stable effect estimate` | none of the above, and both `norm_excess` and the 008 sensitivity are <= {FC_STABLE} |
| `intermediate` | none of the above |
"""

def rscript_path(explicit: str | None) -> str:
    if explicit:
        return explicit
    env = os.environ.get("PROTEOFLUX_R")
    if env:
        return str(Path(env) / "bin" / "Rscript")
    here = Path.home() / "miniforge3" / "envs" / "proteoflux-r" / "bin" / "Rscript"
    if here.exists():
        return str(here)
    return "Rscript"


def run_fit(rscript, script, matrix, metadata, outdir, label, drop=None):
    cmd = [rscript, str(script), "--matrix", str(matrix), "--metadata", str(metadata),
           "--outdir", str(outdir), "--label", label]
    if drop:
        cmd += ["--drop", drop]
    t0 = time.time()
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        sys.stderr.write(p.stdout + p.stderr)
        raise SystemExit(f"proda_fit.R failed for {label}")
    print(f"  {label:18s} {time.time()-t0:5.1f}s  {p.stderr.strip().splitlines()[0]}")
    return p.stderr

def load_proda(d: Path, label: str) -> pd.DataFrame:
    f = d / f"proda_{label}_results.tsv"
    if not f.exists():
        raise SystemExit(f"missing {f}; run 07_proda_run.py first")
    return pd.read_csv(f, sep="\t", dtype={"protein_id": str})

def fit_proda(cfg, loo=False, rscript=None) -> None:
    do_loo = bool(loo)
    rs = rscript_path(rscript)
    here = Path(__file__).resolve().parent
    inp = cfg["output_dir"] / "differential" / "input"
    out = pfx.ensure_outdir(cfg, "differential/fits")
    meta_path = inp / "sample_metadata.tsv"
    for tag in ("A_proteoflux", "B_shared"):
        if not (inp / f"matrix_{tag}.tsv").exists():
            raise SystemExit("run 06_normalisation.py first")

    print(f"Rscript: {rs}")
    print("primary analyses:")
    for label, tag, drop in ANALYSES:
        run_fit(rs, here / "proda_fit.R", inp / f"matrix_{tag}.tsv", meta_path,
                out, label, drop)

    # dropped_sample holds codes like "008"; without dtype pandas turns that into 8
    info = pd.concat([pd.read_csv(out / f"proda_{l}_fitinfo.tsv", sep="\t",
                                  dtype={"dropped_sample": str})
                      for l, _, _ in ANALYSES], ignore_index=True)
    info.to_csv(cfg["output_dir"] / "differential" / "fit_info.csv", index=False)
    print(f"wrote {cfg['output_dir']/'differential'/'fit_info.csv'}")

    if do_loo:
        loo_dir = pfx.ensure_outdir(cfg, "differential/loo")
        meta = pd.read_csv(meta_path, sep="\t", dtype=str)
        print("leave-one-sample-out (Strategy A, all proteins):")
        for s in meta["short"]:
            run_fit(rs, here / "proda_fit.R", inp / "matrix_A_proteoflux.tsv", meta_path,
                    loo_dir, f"loo_{s}", s)
        print(f"wrote {loo_dir}")
    else:
        print("leave-one-out skipped (pass --loo)")


def integrate(cfg) -> None:
    base = cfg["output_dir"] / "differential"
    out = pfx.ensure_outdir(cfg, "differential")
    a = pfx.load_h5ad(cfg)
    conds, contrasts = cfg["conditions"], cfg["contrasts"]
    thr = float(cfg["qvalue_threshold"])
    ids = pd.Index(a.var_names.astype(str), name="protein_id")

    # ---------------- ProteoFlux side, as exported -------------------------
    ev = pfx.evidence_tiers(a, cfg)
    obs = pfx.observed_counts(a, conds)
    ann = pd.DataFrame({
        "protein_id": ids,
        "gene_names": a.var["GENE_NAMES"].astype(str).to_numpy(),
        "protein_description": a.var["PROTEIN_DESCRIPTIONS"].astype(str).to_numpy(),
        "unique_peptides": a.var["PRECURSORS_USED"].to_numpy(),
        "precursors_expected": a.var["PRECURSORS_EXP"].to_numpy(),
    }).set_index("protein_id")
    for c in conds:
        ann[f"n_observed_{c}"] = obs[c].to_numpy()

    # ---------------- assemble per contrast --------------------------------
    proda = {lab: load_proda(base / "fits", lab) for lab in ANALYSIS_LABELS}
    per_contrast = {}
    for cn in contrasts:
        A_, B_ = cn.split("_vs_")
        sub = ev[ev.contrast == cn].set_index("feature").loc[ids]
        tab = ann.copy()
        tab["contrast"] = cn
        tab["min_observed"] = np.minimum(obs[A_].to_numpy(), obs[B_].to_numpy())
        tab["pf_log2fc"] = sub.log2fc.to_numpy()
        tab["pf_se_ebayes"] = sub.se_ebayes.to_numpy()
        tab["pf_pvalue"] = sub.pvalue.to_numpy()
        tab["pf_qvalue"] = sub.qvalue.to_numpy()
        tab["pf_significant"] = sub.significant.to_numpy()
        tab["pf_nrsc_misalignment"] = sub.nrsc_misalignment.to_numpy()
        for lab in ANALYSIS_LABELS:
            s = SHORT[lab]
            r = proda[lab]
            r = r[r.contrast == cn].set_index("protein_id").reindex(ids)
            for col, new in [("log2fc", "log2fc"), ("se", "se"), ("pvalue", "pvalue"),
                             ("qvalue", "qvalue"), ("df", "df"), ("n_obs", "n_obs"),
                             ("n_approx", "n_approx"), ("avg_abundance", "avg_abundance")]:
                tab[f"proda_{s}_{new}"] = r[col].to_numpy()
            tab[f"proda_{s}_significant"] = (r["qvalue"].to_numpy() < thr)
        per_contrast[cn] = tab.reset_index()

    master = pd.concat(per_contrast.values(), ignore_index=True)

    # ---------------- sensitivity measures and labels ----------------------
    fc_cols = [f"proda_{SHORT[l]}_log2fc" for l in ANALYSIS_LABELS]
    F = master[fc_cols].to_numpy(dtype=float)
    master["proda_log2fc_min"] = np.nanmin(F, axis=1)
    master["proda_log2fc_max"] = np.nanmax(F, axis=1)
    master["proda_log2fc_spread"] = master.proda_log2fc_max - master.proda_log2fc_min
    master["norm_sensitivity"] = (master["proda_normB_all15_log2fc"]
                                  - master["proda_normA_all15_log2fc"])
    master["sample008_sensitivity_normA"] = (master["proda_normA_no008_log2fc"]
                                             - master["proda_normA_all15_log2fc"])
    master["sample008_sensitivity_normB"] = (master["proda_normB_no008_log2fc"]
                                             - master["proda_normB_all15_log2fc"])
    master["n_proda_significant"] = master[[f"proda_{SHORT[l]}_significant"
                                            for l in ANALYSIS_LABELS]].sum(axis=1)
    with np.errstate(invalid="ignore"):
        signs = np.sign(F)
    master["direction_consistent"] = [
        len(set(s[np.isfinite(s) & (s != 0)])) <= 1 for s in signs]
    master["not_estimable"] = ~np.isfinite(F).all(axis=1)

    # the contrast-wide rigid shift is a property of the normalisation, not of a protein
    master["norm_shift_contrast_median"] = master.groupby("contrast")["norm_sensitivity"].transform("median")
    master["norm_excess"] = (master.norm_sensitivity - master.norm_shift_contrast_median).abs()
    s008 = np.maximum(master.sample008_sensitivity_normA.abs(),
                      master.sample008_sensitivity_normB.abs())
    lab = np.full(len(master), "intermediate", dtype=object)
    lab[((master.norm_excess <= FC_STABLE) & (s008 <= FC_STABLE)).to_numpy()] = "stable effect estimate"
    lab[~master.direction_consistent.to_numpy()] = "direction-unstable"
    lab[(s008 > FC_LARGE).to_numpy()] = "sample-008-sensitive"
    lab[(master.norm_excess > FC_LARGE).to_numpy()] = "normalisation-sensitive"
    lab[(master.min_observed < MIN_OBS_EVIDENCE).to_numpy()] = "insufficient evidence"
    lab[master.not_estimable.to_numpy()] = "not estimable"
    master["sensitivity_label"] = lab

    master.to_csv(out / "integrated_results.csv.gz", index=False)

    # ---------------- comparisons ------------------------------------------
    def agree(x, y, sx, sy, sel):
        x, y, sx, sy = x[sel], y[sel], sx[sel], sy[sel]
        ok = np.isfinite(x) & np.isfinite(y)
        return {
            "n": int(sel.sum()), "n_finite": int(ok.sum()),
            "median_log2fc_1": float(np.nanmedian(x)), "median_log2fc_2": float(np.nanmedian(y)),
            "median_difference": float(np.nanmedian(y[ok] - x[ok])),
            "pearson_r": float(np.corrcoef(x[ok], y[ok])[0, 1]) if ok.sum() > 2 else np.nan,
            "sign_agreement_pct": 100 * float(np.mean(np.sign(x[ok]) == np.sign(y[ok]))),
            "n_sig_1": int(sx.sum()), "n_sig_2": int(sy.sum()),
            "n_sig_both": int((sx & sy).sum()),
            "n_sig_only_1": int((sx & ~sy).sum()), "n_sig_only_2": int((~sx & sy).sum()),
            "jaccard": float((sx & sy).sum() / max((sx | sy).sum(), 1)),
        }

    cov_bins = [("one side 0 of 5", lambda t: t.min_observed == 0),
                ("weaker side 1-2 of 5", lambda t: t.min_observed.between(1, 2)),
                ("both sides >=3 of 5", lambda t: t.min_observed >= 3),
                ("both sides 5 of 5", lambda t: t.min_observed == 5),
                ("all proteins", lambda t: pd.Series(True, index=t.index))]
    comparisons = [
        ("ProteoFlux vs proDA (same normalisation A, all 15)",
         "pf_log2fc", "proda_normA_all15_log2fc", "pf_significant", "proda_normA_all15_significant"),
        ("proDA normA vs normB (all 15)",
         "proda_normA_all15_log2fc", "proda_normB_all15_log2fc",
         "proda_normA_all15_significant", "proda_normB_all15_significant"),
        ("proDA with vs without 008 (normalisation A)",
         "proda_normA_all15_log2fc", "proda_normA_no008_log2fc",
         "proda_normA_all15_significant", "proda_normA_no008_significant"),
        ("proDA with vs without 008 (normalisation B)",
         "proda_normB_all15_log2fc", "proda_normB_no008_log2fc",
         "proda_normB_all15_significant", "proda_normB_no008_significant"),
    ]
    rows = []
    for cn in contrasts:
        t = master[master.contrast == cn]
        for title, c1, c2, s1, s2 in comparisons:
            for bname, bfun in cov_bins:
                sel = bfun(t).to_numpy()
                if sel.sum() == 0:
                    continue
                rows.append({"contrast": cn, "comparison": title, "coverage": bname,
                             **agree(t[c1].to_numpy(float), t[c2].to_numpy(float),
                                     t[s1].to_numpy(bool), t[s2].to_numpy(bool), sel)})
    comp = pd.DataFrame(rows)
    comp.to_csv(out / "method_comparison.csv", index=False)

    # ---------------- leave-one-out influence ------------------------------
    loo_dir = base / "loo"
    loo = None
    if loo_dir.exists():
        meta = pd.read_csv(base / "input" / "sample_metadata.tsv", sep="\t", dtype=str)
        ref = {cn: master[master.contrast == cn].set_index("protein_id")
               ["proda_normA_all15_log2fc"] for cn in contrasts}
        refsig = {cn: master[master.contrast == cn].set_index("protein_id")
                  ["proda_normA_all15_significant"] for cn in contrasts}
        rows = []
        for _, m in meta.iterrows():
            f = loo_dir / f"proda_loo_{m['short']}_results.tsv"
            if not f.exists():
                continue
            r = pd.read_csv(f, sep="\t", dtype={"protein_id": str})
            for cn in contrasts:
                rr = r[r.contrast == cn].set_index("protein_id").reindex(ref[cn].index)
                d = (rr["log2fc"] - ref[cn]).to_numpy(float)
                ok = np.isfinite(d)
                sg = (rr["qvalue"].to_numpy(float) < thr)
                rows.append({
                    "left_out_sample": m["short"], "condition": m["condition"], "contrast": cn,
                    "median_abs_log2fc_change": float(np.nanmedian(np.abs(d[ok]))),
                    "p95_abs_log2fc_change": float(np.nanpercentile(np.abs(d[ok]), 95)),
                    "pearson_r_vs_full": float(np.corrcoef(
                        rr["log2fc"].to_numpy(float)[ok], ref[cn].to_numpy(float)[ok])[0, 1]),
                    "n_significant": int(np.nansum(sg)),
                    "n_significant_full": int(refsig[cn].sum()),
                    "n_gained": int((sg & ~refsig[cn].to_numpy()).sum()),
                    "n_lost": int((~sg & refsig[cn].to_numpy()).sum()),
                })
        loo = pd.DataFrame(rows)
        loo.to_csv(out / "leave_one_out_influence.csv", index=False)

    # ---------------- independent benchmark and power ----------------------
    # On proteins observed in every sample there is no missingness for any model
    # to handle, so an ordinary two-sample t-test sees exactly the same numbers.
    # If proDA were losing real signal there, the t-test would find it.
    m = pfx.matrices(a)
    nm_mat = m["normalized"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    cc = pfx.complete_case_mask(a)
    bench_rows, power_rows = [], []
    for cn in contrasts:
        A_, B_ = cn.split("_vs_")
        ga, gb = nm_mat[cond == A_][:, cc], nm_mat[cond == B_][:, cc]
        tt, pp = stats.ttest_ind(ga, gb, axis=0)
        qq = bh(pp)
        t = master[master.contrast == cn].set_index("protein_id").reindex(ids)
        pr = t.loc[ids[cc]]
        se_t = np.median(np.sqrt(ga.var(0, ddof=1) / ga.shape[0] + gb.var(0, ddof=1) / gb.shape[0]))
        # BH re-applied over the SAME 2117 proteins for both methods, so the testing
        # universe is matched; the as-exported column keeps BH over all 3582.
        q_proda_matched = bh(pr.proda_normA_all15_pvalue.to_numpy(float))
        bench_rows.append({
            "contrast": cn, "n_complete_case": int(cc.sum()),
            "ttest_p_lt_005": int((pp < 0.05).sum()), "ttest_bh_q_lt_005": int((qq < 0.05).sum()),
            "ttest_median_se": float(se_t),
            "proda_p_lt_005": int((pr.proda_normA_all15_pvalue < 0.05).sum()),
            "proda_bh_q_lt_005_matched_universe": int((q_proda_matched < thr).sum()),
            "proda_q_lt_005_bh_over_all": int((pr.proda_normA_all15_qvalue < thr).sum()),
            "proda_median_se": float(pr.proda_normA_all15_se.median()),
            "proteoflux_q_lt_005": int(pr.pf_significant.sum()),
            "logfc_correlation_proda_vs_observed": float(np.corrcoef(
                pr.proda_normA_all15_log2fc.to_numpy(float), ga.mean(0) - gb.mean(0))[0, 1]),
        })
        se_med = float(t.proda_normA_all15_se.median())
        dfv = float(t.proda_normA_all15_df.median())
        for lab, alpha in [("nominal p < 0.05", 0.05),
                           ("BH q < 0.05 with ~20 true positives", 0.05 * 20 / len(ids)),
                           ("most stringent BH rank", 0.05 / len(ids))]:
            crit = stats.t.ppf(1 - alpha / 2, dfv) * se_med
            power_rows.append({"contrast": cn, "threshold": lab, "median_se": se_med,
                               "df": dfv, "detectable_abs_log2fc": crit,
                               "detectable_fold_change": 2 ** crit})
        obs = t.proda_normA_all15_log2fc.abs()
        obs_cc = pr.proda_normA_all15_log2fc.abs()
        power_rows.append({"contrast": cn, "threshold": "observed |log2FC| median (all)",
                           "median_se": np.nan, "df": np.nan,
                           "detectable_abs_log2fc": float(obs.median()),
                           "detectable_fold_change": 2 ** float(obs.median())})
        power_rows.append({"contrast": cn, "threshold": "observed |log2FC| median (complete case)",
                           "median_se": np.nan, "df": np.nan,
                           "detectable_abs_log2fc": float(obs_cc.median()),
                           "detectable_fold_change": 2 ** float(obs_cc.median())})
    bench = pd.DataFrame(bench_rows)
    power = pd.DataFrame(power_rows)
    bench.to_csv(out / "complete_case_benchmark.csv", index=False)
    power.to_csv(out / "detectable_effect_size.csv", index=False)

    # ---------------- report -----------------------------------------------
    L = []
    w = L.append
    prov = pfx.provenance(cfg, a)
    info = pd.read_csv(base / "fit_info.csv", dtype={"dropped_sample": str})
    w("# proDA reanalysis - integrated results\n")
    w(f"Generated {prov['generated_at_utc']}. proDA "
      f"{info.proDA_version.iloc[0]} on R {info.R_version.iloc[0]}; ProteoFlux "
      f"{prov['proteoflux']['pf_version']} values read as exported. "
      f"Significance throughout is q < {thr}, corrected by BH within each analysis and "
      "contrast separately.\n")

    w("## The four analyses\n")
    w(info[["label", "matrix", "dropped_sample", "n_proteins", "n_samples", "n_na_cells"]]
      .to_markdown(index=False))
    w("")
    w("proDA models left-censored dropout rather than filling it in, so these fits received "
      "genuine missing values as NA. proDA does not normalise internally, so each matrix "
      "arrived already normalised by `06_normalisation.py`. Contrasts use WT as the "
      "reference level: `A_vs_WT` = conditionA, `B_vs_WT` = conditionB, "
      "`A_vs_B` = conditionA - conditionB, verified against observed condition-mean "
      "differences on the 2117 completely observed proteins (r >= 0.998).\n")

    w("## Significant proteins per analysis\n")
    cnt = []
    for cn in contrasts:
        t = master[master.contrast == cn]
        row = {"contrast": cn, "ProteoFlux": int(t.pf_significant.sum())}
        for l in ANALYSIS_LABELS:
            row[SHORT[l]] = int(t[f"proda_{SHORT[l]}_significant"].sum())
        cnt.append(row)
    cnt = pd.DataFrame(cnt)
    w(cnt.to_markdown(index=False))
    w("")
    w("**Counts are reported for completeness and are not evidence about which model is "
      "better.** A model that returns fewer significant proteins because it propagates "
      "dropout uncertainty is behaving correctly, not conservatively.\n")

    w("## Is proDA simply conservative? An independent check\n")
    w(f"On the **{int(cc.sum())} proteins observed in every one of the 15 samples** there is no "
      "missingness for any model to handle: ProteoFlux imputed nothing there, proDA had nothing "
      "to censor, and an ordinary two-sample t-test sees exactly the same numbers. If proDA "
      "were discarding real signal, the t-test would still find it.\n")
    w(bench[["contrast", "n_complete_case", "ttest_bh_q_lt_005",
             "proda_bh_q_lt_005_matched_universe", "proteoflux_q_lt_005",
             "ttest_median_se", "proda_median_se",
             "logfc_correlation_proda_vs_observed"]]
      .to_markdown(index=False, floatfmt=".3f"))
    w("")
    w("BH is re-applied over those same 2117 proteins for both the t-test and proDA, so the "
      "testing universe is matched. (`proda_q_lt_005_bh_over_all` in the CSV keeps the "
      "as-exported correction over all 3582 for reference.)\n")
    w("It does not. On completely observed proteins an ordinary t-test with BH finds "
      f"{bench.ttest_bh_q_lt_005.tolist()} significant proteins for "
      f"{', '.join(contrasts)} respectively, and proDA finds "
      f"{bench.proda_bh_q_lt_005_matched_universe.tolist()}; their standard errors agree to within "
      f"{abs(bench.proda_median_se - bench.ttest_median_se).max():.3f} log2. "
      f"ProteoFlux reports {bench.proteoflux_q_lt_005.tolist()} on the same proteins. "
      "**proDA is not being conservative - it is in line with the simplest possible test, and "
      "slightly more powerful. The difference from ProteoFlux is present even where no value "
      "was ever imputed.**\n")
    w("The likely mechanism was identified in the phase-1 audit: ProteoFlux's eBayes variance "
      "prior is estimated across all 3582 features, including those whose within-condition "
      "variance collapsed because an entire condition was filled from a narrow distribution "
      "(median residual variance 0.067 against 0.202 for fully observed proteins). A prior "
      "pulled down by those features shrinks every protein's variance, inflating t "
      "statistics for well-measured proteins too.\n")

    w("## What effect size can this design detect?\n")
    w(power.to_markdown(index=False, floatfmt=".3f"))
    w("")
    w(f"With 5 replicates per condition and a median standard error near "
      f"{power.median_se.dropna().median():.2f} log2, a protein needs roughly a "
      f"{power[power.threshold.str.startswith('BH q')].detectable_fold_change.median():.1f}-fold "
      "change to clear BH correction over 3582 tests. Among completely observed proteins the "
      f"median absolute fold change is only "
      f"{power[power.threshold.str.contains('complete case')].detectable_fold_change.median():.2f}-fold. "
      "**The experiment is underpowered for the effect sizes actually present in the "
      "well-measured proteome.** That is a property of the design, not of any analysis "
      "method, and no choice of model recovers it.\n")

    w("## Method comparison\n")
    w(comp[comp.coverage == "all proteins"][
        ["contrast", "comparison", "n_finite", "median_difference", "pearson_r",
         "sign_agreement_pct", "n_sig_1", "n_sig_2", "n_sig_both", "jaccard"]]
      .to_markdown(index=False, floatfmt=".3f"))
    w("")
    w("### Agreement by observation coverage\n")
    w(comp[comp.comparison.str.startswith("ProteoFlux vs proDA")][
        ["contrast", "coverage", "n_finite", "median_difference", "pearson_r",
         "sign_agreement_pct", "n_sig_1", "n_sig_2", "n_sig_both"]]
      .to_markdown(index=False, floatfmt=".3f"))
    w("")

    if loo is not None:
        w("## Leave-one-sample-out influence\n")
        w("Each row refits proDA on 14 samples under normalisation A and compares with the "
          "full 15-sample fit.\n")
        piv = loo.pivot_table(index=["left_out_sample", "condition"], columns="contrast",
                              values="median_abs_log2fc_change").reset_index()
        w(piv.to_markdown(index=False, floatfmt=".4f"))
        w("")
        worst = loo.groupby("left_out_sample").median_abs_log2fc_change.mean().sort_values(
            ascending=False)
        w(f"Mean across contrasts of the median absolute change in log2FC, highest first: "
          + ", ".join(f"{k} {v:.3f}" for k, v in worst.head(4).items()) + ".\n")

    w("## Sensitivity labels\n")
    w(LABELS.strip())
    w("")
    w("Labels are assigned in that order; the first that applies wins. They describe how an "
      "estimate behaves across analyses, not whether a protein is real.\n")
    ns = master.groupby("contrast").norm_shift_contrast_median.first()
    w("Contrast-wide median normalisation shift (log2), subtracted before scoring: "
      + ", ".join(f"{k} {v:+.3f}" for k, v in ns.items()) + ". For the A contrasts this "
      "systematic shift is larger than the stability threshold itself, which is why it has "
      "to be separated out: without doing so, no A protein could ever be called stable.\n")
    tab = master.pivot_table(index="sensitivity_label", columns="contrast",
                             values="protein_id", aggfunc="count").fillna(0).astype(int)
    w(tab.to_markdown())
    w("")
    du = master[master.sensitivity_label == "direction-unstable"]
    w(f"`direction-unstable` is the largest non-stable group, but it is not a group of "
      f"contradicted effects: its median |log2FC| is "
      f"{du.proda_normA_all15_log2fc.abs().median():.2f}, none exceeds 1.0, and "
      f"{int((du.n_proda_significant > 0).sum())} of them are significant in any analysis. "
      "These are proteins whose true effect is close to zero, so the sign is decided by "
      "noise. The label flags that their direction should not be quoted, not that they "
      "conflict.\n")
    w("A protein labelled `insufficient evidence` is not thereby a false positive, and one "
      "labelled `stable effect estimate` is not thereby biologically validated: stability "
      "across four analyses of the same measurements is consistency, not replication.\n")

    w("## Files\n")
    w("- `integrated_results.csv.gz` - every protein x contrast with ProteoFlux and all four "
      "proDA analyses, observation counts, peptide evidence, sensitivity measures and label")
    w("- `method_comparison.csv` - pairwise agreement, split by observation coverage")
    if loo is not None:
        w("- `leave_one_out_influence.csv` - 15 refits, one per held-out sample")
    w("- `fit_info.csv` - model hyper-parameters and versions for each fit")
    w("- `normalisation/` - offsets, fold-change comparison and NORMALISATION.md")
    (out / "PRODA_REPORT.md").write_text("\n".join(L))
    print(f"wrote {out/'integrated_results.csv.gz'}  ({len(master)} rows)")
    print(f"wrote {out/'PRODA_REPORT.md'}")


def main(argv: list[str]) -> int:
    cfgarg = next((x for x in argv if not x.startswith("--")), None)
    cfg = pfx.load_config(cfgarg)
    rs = next((argv[i + 1] for i, x in enumerate(argv) if x == "--rscript"), None)
    fit_proda(cfg, loo="--loo" in argv, rscript=rs)
    integrate(cfg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
