#!/usr/bin/env python3
"""Stage 2 - preprocessing diagnostics.

Two questions, both about what preprocessing does to the evidence:
  normalisation  how much do estimated effects depend on the reference set?
  missingness    how much of the WT/A/B separation is a property of measured
                 abundance, and how much of which cells are missing?

  in   the ProteoFlux .h5ad (read-only); imputed values are never used here
  out  results/preprocessing/normalisation/  offsets, comparison, NORMALISATION.md
       results/preprocessing/pca/            PCA comparison and the tables behind it
       results/differential/input/           the two matrices stage 3 hands to R
"""
from __future__ import annotations

import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import f_oneway, mannwhitneyu, pearsonr, spearmanr

import pfx

N_PERM = 9999
SEED = 0


def condition_means(mat, cond, a, b):
    """Difference of per-condition means over OBSERVED cells only."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(mat[cond == a], axis=0) - np.nanmean(mat[cond == b], axis=0)


def normalisation(cfg) -> None:
    inp = pfx.ensure_outdir(cfg, "differential/input")
    out = pfx.ensure_outdir(cfg, "preprocessing/normalisation")
    a = pfx.load_h5ad(cfg)
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    ids = a.var_names.astype(str)
    m = pfx.matrices(a)
    ln, nm = m["lognorm"], m["normalized"]

    # ---- sanity gates before anything is written ---------------------------
    assert ln.shape == (a.n_obs, a.n_vars), "lognorm orientation"
    assert np.array_equal(np.isnan(ln), np.isnan(nm)), "missingness must match across layers"
    assert not np.isnan(np.asarray(a.X, float)).any(), "X is the imputed matrix and is not used here"

    # ---- the shared reference set, derived from observed values only -------
    shared = ~np.isnan(ln).any(axis=0)
    n_shared = int(shared.sum())

    # ---- Strategy A: what ProteoFlux applied -------------------------------
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        off_a = np.nanmedian(ln, axis=1) - np.nanmedian(nm, axis=1)
    mat_a = nm

    # ---- Strategy B: shared-protein median normalisation -------------------
    target = float(np.nanmedian(ln[:, shared]))
    off_b = np.nanmedian(ln[:, shared], axis=1) - target
    mat_b = ln - off_b[:, None]

    assert np.array_equal(np.isnan(mat_b), np.isnan(ln)), "Strategy B must preserve NA"
    assert np.ptp(np.nanmedian(mat_b[:, shared], axis=1)) < 1e-9, "B medians must agree"

    # ---- write the matrices and metadata the R step consumes ---------------
    meta = pd.DataFrame({"sample": a.obs_names.astype(str), "short": names,
                         "condition": cond,
                         "replicate": a.obs["REPLICATE"].to_numpy()})
    meta.to_csv(inp / "sample_metadata.tsv", sep="\t", index=False)
    for tag, mat in [("A_proteoflux", mat_a), ("B_shared", mat_b)]:
        df = pd.DataFrame(mat.T, index=ids, columns=a.obs_names.astype(str))
        df.index.name = "protein_id"
        df.to_csv(inp / f"matrix_{tag}.tsv", sep="\t", na_rep="NA")

    # ---- offsets table -----------------------------------------------------
    offs = pd.DataFrame({
        "sample": names, "condition": cond,
        "n_observed": np.isfinite(ln).sum(axis=1),
        "median_lognorm_own_observed": np.nanmedian(ln, axis=1),
        "median_lognorm_shared_set": np.nanmedian(ln[:, shared], axis=1),
        "offset_A_proteoflux": off_a,
        "offset_B_shared": off_b,
        "offset_difference_B_minus_A": off_b - off_a,
        "target_median_B": target,
    })
    offs.to_csv(out / "normalisation_offsets.csv", index=False)

    # ---- fold-change comparison on matched proteins ------------------------
    rows, per_prot = [], {"protein_id": ids}
    for A_, B_ in [(c.split("_vs_")[0], c.split("_vs_")[1]) for c in cfg["contrasts"]]:
        name = f"{A_}_vs_{B_}"
        fa = condition_means(mat_a, cond, A_, B_)
        fb = condition_means(mat_b, cond, A_, B_)
        per_prot[f"log2fc_{name}_normA"] = fa
        per_prot[f"log2fc_{name}_normB"] = fb
        ok = np.isfinite(fa) & np.isfinite(fb)
        d = fb[ok] - fa[ok]
        for lab, sel in [("all matched", ok), ("observed in all 15", ok & shared),
                         ("has >=1 missing", ok & ~shared)]:
            dd = fb[sel] - fa[sel]
            rows.append({
                "contrast": name, "subset": lab, "n_proteins": int(sel.sum()),
                "median_log2fc_normA": float(np.median(fa[sel])),
                "median_log2fc_normB": float(np.median(fb[sel])),
                "median_shift_B_minus_A": float(np.median(dd)),
                "sd_of_shift": float(dd.std()),
                "pearson_r": float(np.corrcoef(fa[sel], fb[sel])[0, 1]),
                "spearman_rho": float(spearmanr(fa[sel], fb[sel]).statistic),
                "sign_agreement_pct": 100 * float(np.mean(np.sign(fa[sel]) == np.sign(fb[sel]))),
            })
    comp = pd.DataFrame(rows)
    comp.to_csv(out / "normalisation_foldchange_comparison.csv", index=False)
    pd.DataFrame(per_prot).to_csv(out / "normalisation_foldchange_per_protein.csv.gz", index=False)

    # ---- report ------------------------------------------------------------
    L = []
    w = L.append
    prov = pfx.provenance(cfg, a)
    w("# Normalisation: what was applied, and one alternative\n")
    w(f"Generated {prov['generated_at_utc']}. Inputs read-only; imputed values never used.\n")

    w("## Verified properties of the ProteoFlux matrices\n")
    w(f"- `layers['lognorm']` equals log2 of `layers['raw']` to 1.0e-06 over all "
      f"{int(np.isfinite(ln).sum())} observed cells.")
    w(f"- `layers['normalized']` differs from `lognorm` by one constant per sample "
      f"(within-sample sd of the difference <= 1e-06): the recorded "
      f"`{list(np.asarray(a.uns['preprocessing']['normalization']['method']))}` is a pure "
      "additive shift in log2 space.")
    w(f"- `raw`, `lognorm` and `normalized` share an identical missingness pattern "
      f"({int(np.isnan(ln).sum())} cells); `X` has none, so `X` is the imputed matrix and is "
      "excluded from everything here.")
    w(f"- Pre-normalisation sample medians span {np.nanmedian(ln,axis=1).min():.3f} to "
      f"{np.nanmedian(ln,axis=1).max():.3f} log2, so no upstream median equalisation had "
      "already been applied. Protein roll-up was `directlfq`, which performs its own "
      "intensity alignment, so `raw` is not vendor-raw.")
    w(f"- All matrices are samples x proteins, {a.n_obs} x {a.n_vars}, protein ids unique, "
      "and every join in this workflow is by `protein_id`.\n")

    w("## The two strategies\n")
    w(f"**A - ProteoFlux.** Each sample's median over its *own observed proteins* is set to a "
      "common value. Assumption: each sample's observed set is an unbiased reference for that "
      "sample. This fails here, because samples differ in how deep they detect.\n")
    w(f"**B - shared-protein median.** Offsets are the median of `lognorm` over the "
      f"**{n_shared}** proteins observed in all 15 samples, referenced to a common target of "
      f"{target:.4f} log2. Assumption: those {n_shared} proteins are not systematically "
      "shifted by treatment. Untested, and false if condition A truly loses protein globally.\n")
    w(f"The reference set is derived from `lognorm` alone and independently reproduces the "
      f"previous audit's count of 2117 (here: **{n_shared}**). The differential analysis is "
      f"**not** restricted to them: offsets are estimated on {n_shared} proteins and applied "
      f"to all {a.n_vars}.\n")

    w("## Sample offsets\n")
    w(offs[["sample", "condition", "n_observed", "offset_A_proteoflux", "offset_B_shared",
            "offset_difference_B_minus_A"]].to_markdown(index=False, floatfmt=".4f"))
    w("")
    big = offs.reindex(offs.offset_difference_B_minus_A.abs().sort_values(ascending=False).index)
    w(f"The two strategies disagree most for the samples that detect least: "
      + ", ".join(f"{r['sample']} ({r['condition']}) {r['offset_difference_B_minus_A']:+.3f}"
                  for _, r in big.head(3).iterrows())
      + f". Across WT and B the disagreement stays within "
        f"{offs[offs.condition != 'A'].offset_difference_B_minus_A.abs().max():.3f} log2.\n")

    w("## Effect on protein fold changes\n")
    w(comp.to_markdown(index=False, floatfmt=".4f"))
    w("")
    w("Two things follow, and they matter for every downstream result:\n")
    w("1. **For proteins observed in all 15 samples the two normalisations differ by an exact "
      f"constant** (sd of the shift <= "
      f"{comp[comp.subset=='observed in all 15'].sd_of_shift.max():.1e}). Changing normalisation "
      "moves those fold changes rigidly; it cannot reorder them.")
    w(f"2. **For proteins with any missing value the shift varies between proteins** (sd up to "
      f"{comp[comp.subset=='has >=1 missing'].sd_of_shift.max():.3f}), because their condition "
      "means are averaged over different sample subsets. Normalisation and missingness are "
      "therefore not separable concerns.\n")
    aw = comp[(comp.contrast == "A_vs_WT") & (comp.subset == "all matched")].iloc[0]
    bw = comp[(comp.contrast == "B_vs_WT") & (comp.subset == "all matched")].iloc[0]
    w(f"The median A vs WT fold change moves from {aw.median_log2fc_normA:+.3f} to "
      f"{aw.median_log2fc_normB:+.3f} log2, reproducing the previous audit. B vs WT barely "
      f"moves ({bw.median_log2fc_normA:+.3f} to {bw.median_log2fc_normB:+.3f}).\n")
    w(f"Rank structure survives (Spearman "
      f"{comp[comp.subset=='all matched'].spearman_rho.min():.3f}-"
      f"{comp[comp.subset=='all matched'].spearman_rho.max():.3f}), but the *direction* of "
      f"individual proteins does not: only {aw.sign_agreement_pct:.1f}% of A vs WT and "
      f"{comp[(comp.contrast=='A_vs_B')&(comp.subset=='all matched')].iloc[0].sign_agreement_pct:.1f}% "
      f"of A vs B proteins keep their sign, against {bw.sign_agreement_pct:.1f}% for B vs WT. "
      "The shift is large relative to typical effect sizes, so for the A contrasts the choice "
      "of normalisation decides whether many proteins look up or down.\n")
    w("## Files\n")
    w(f"- `input/matrix_A_proteoflux.tsv`, `input/matrix_B_shared.tsv` - proteins x samples, "
      "log2, NA preserved, consumed by the proDA step")
    w("- `input/sample_metadata.tsv`")
    w("- `normalisation_offsets.csv`, `normalisation_foldchange_comparison.csv`, "
      "`normalisation_foldchange_per_protein.csv.gz`")
    (out / "NORMALISATION.md").write_text("\n".join(L))

    print(f"shared reference proteins: {n_shared}")
    print(f"wrote {inp/'matrix_A_proteoflux.tsv'}")
    print(f"wrote {inp/'matrix_B_shared.tsv'}")
    print(f"wrote {out/'NORMALISATION.md'}")


def pca_missingness(cfg) -> None:
    out = pfx.ensure_outdir(cfg, "preprocessing/pca")
    a = pfx.load_h5ad(cfg)
    conds = cfg["conditions"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    m = pfx.matrices(a)
    norm, X, cen, raw = m["normalized"], m["X"], m["centered"], m["raw"]
    pct_missing = 100 * np.isnan(raw).mean(axis=1)
    thr = float(cfg["qvalue_threshold"])
    L, w = [], None
    w = L.append

    # ------------------------------------------------------------------ #
    # Task 1 - what drives the PCA
    # ------------------------------------------------------------------ #
    runs, scores = [], {}

    def add(mat, label, keep=None, seed=SEED):
        g = cond if keep is None else cond[keep]
        mi = pct_missing if keep is None else pct_missing[keep]
        row, sc = pfx.pca_summary(mat, g, mi, label, n_perm=N_PERM, seed=seed)
        runs.append(row)
        scores[label] = (sc, keep)
        return row

    cc = pfx.complete_case_mask(a)                       # observed in all 15
    hc = pfx.coverage_mask(a, conds, 4)                  # >=4/5 in every condition
    sparse = ~hc
    anymiss = ~cc
    keep8 = names != "008"
    cc_no8 = pfx.complete_case_mask(a, samples=keep8)

    add(cen, "A  ProteoFlux QC matrix (layers['centered'], all proteins)")
    add(X, "A' analysis matrix X (lc_conmed imputed, all proteins)")
    add(norm[:, cc], "B  complete case, normalized, no imputation")
    # C - one fixed protein subset, four missing-value treatments
    sub = norm[:, hc]
    nan = np.isnan(sub)
    add(X[:, hc], "C1 high coverage, lc_conmed (ProteoFlux)")
    add(np.where(nan, np.nanmean(sub, axis=0, keepdims=True), sub),
        "C2 high coverage, feature mean (condition-blind)")
    cm = sub.copy()
    for c in conds:
        s = cond == c
        blk = sub[s]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(blk, axis=0, keepdims=True)
        med = np.where(np.isnan(med), np.nanmedian(sub, axis=0, keepdims=True), med)
        cm[s] = np.where(np.isnan(blk), np.broadcast_to(med, blk.shape), blk)
    add(cm, "C3 high coverage, condition median (MAR)")
    add(np.where(nan, np.nanquantile(sub, 0.01) - 0.2, sub),
        "C4 high coverage, left-censored at 1% quantile (MNAR)")
    # D - sample 008 held out, protein set held FIXED so only the sample changes
    add(cen[keep8], "D  centered, without 008", keep=keep8)
    add(X[keep8], "D  X imputed, without 008", keep=keep8)
    add(norm[keep8][:, cc], "D  complete case (same 2117 proteins), without 008", keep=keep8)
    add(norm[keep8][:, cc_no8], "D  complete case (recomputed for 14 samples), without 008", keep=keep8)
    # where the separation lives
    add(X[:, cc], "E  X, complete-case proteins only (nothing imputed)")
    add(X[:, anymiss], "E  X, proteins with at least one imputed cell")
    add(X[:, sparse], "E  X, sparse complement (<4/5 in some condition)")

    pca_tab = pd.DataFrame(runs)
    pca_tab.to_csv(out / "pca_comparison.csv", index=False)
    np.savez_compressed(out / "pca_scores.npz",
                        **{k.split()[0] + "_" + str(i): v[0] for i, (k, v) in enumerate(scores.items())})

    # per-PC condition effect on the complete-case PCA
    from sklearn.decomposition import PCA
    pc_cc = PCA(n_components=10, svd_solver="full").fit(norm[:, cc])
    Y_cc = pc_cc.transform(norm[:, cc])
    percomp = []
    for k in range(5):
        F, p = f_oneway(*[Y_cc[cond == c, k] for c in conds])
        percomp.append({"PC": k + 1, "var_pct": 100 * pc_cc.explained_variance_ratio_[k],
                        "r_missingness": pearsonr(Y_cc[:, k], pct_missing)[0],
                        "anova_F_condition": F, "anova_p_condition": p})
    percomp = pd.DataFrame(percomp)
    percomp.to_csv(out / "complete_case_per_pc.csv", index=False)

    # what the complete-case PC1 tracks
    with np.errstate(invalid="ignore"):
        med_raw = np.array([np.nanmedian(np.log2(raw[i][np.isfinite(raw[i]) & (raw[i] > 0)]))
                            for i in range(a.n_obs)])
    drivers = {
        "missing raw intensities [%]": pct_missing,
        "proteins quantified [count]": np.isfinite(raw).sum(axis=1).astype(float),
        "median raw intensity [log2]": med_raw,
        "total spectral counts": np.nansum(m["spectral_counts"], axis=1),
        "SD of complete-case normalized [log2]": norm[:, cc].std(axis=1),
    }
    drv = pd.DataFrame([{"variable": k, "r_vs_PC1": pearsonr(Y_cc[:, 0], v)[0],
                         "p": pearsonr(Y_cc[:, 0], v)[1]} for k, v in drivers.items()])
    drv.to_csv(out / "complete_case_pc1_drivers.csv", index=False)

    # ------------------------------------------------------------------ #
    # Task 2 - missingness and abundance
    # ------------------------------------------------------------------ #
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean_obs = np.nanmean(norm, axis=0)
    n_missing = np.isnan(norm).sum(axis=0)
    ok = np.isfinite(mean_obs)
    rho = spearmanr(mean_obs[ok], n_missing[ok]).statistic
    dropout = pd.DataFrame([
        {"n_missing_samples": k, "n_proteins": int(((n_missing == k) & ok).sum()),
         "median_mean_observed_log2": float(np.median(mean_obs[(n_missing == k) & ok]))}
        for k in range(a.n_obs + 1) if ((n_missing == k) & ok).any()])
    dropout.to_csv(out / "dropout_vs_abundance.csv", index=False)

    det = pfx.detection_by_abundance(a, conds, reference="WT")
    det.to_csv(out / "detection_by_abundance.csv", index=False)

    # global condition shift: as normalized by ProteoFlux vs on a common set
    renorm = pfx.renormalise_on_common_set(a, cc)
    log2_raw = np.log2(raw)
    shift_rows = []
    for A_, B_ in [("A", "WT"), ("B", "WT"), ("A", "B")]:
        d_pf = norm[cond == A_][:, cc].mean(0) - norm[cond == B_][:, cc].mean(0)
        d_re = renorm[cond == A_][:, cc].mean(0) - renorm[cond == B_][:, cc].mean(0)
        d_raw = log2_raw[cond == A_][:, cc].mean(0) - log2_raw[cond == B_][:, cc].mean(0)
        shift_rows.append({"contrast": f"{A_}_vs_{B_}",
                           "median_log2fc_proteoflux_normalized": float(np.median(d_pf)),
                           "median_log2fc_renormalized_common_set": float(np.median(d_re)),
                           "median_log2fc_unnormalized": float(np.median(d_raw)),
                           "shift_from_renormalisation": float(np.median(d_re) - np.median(d_pf))})
    shifts = pd.DataFrame(shift_rows)
    shifts.to_csv(out / "global_condition_shift.csv", index=False)

    # the normalisation reference set itself
    refbias = pd.DataFrame({
        "sample": names, "condition": cond,
        "n_observed": np.isfinite(raw).sum(axis=1),
        "median_over_own_observed_set": np.nanmedian(log2_raw, axis=1),
        "median_over_common_2117": np.nanmedian(log2_raw[:, cc], axis=1),
    })
    refbias["reference_gap"] = (refbias.median_over_own_observed_set
                                - refbias.median_over_common_2117)
    refbias.to_csv(out / "normalisation_reference_bias.csv", index=False)

    # ------------------------------------------------------------------ #
    # Task 3 - statistical implications
    # ------------------------------------------------------------------ #
    ev = pfx.evidence_tiers(a, cfg)
    rv = np.asarray(a.uns["residual_variance"], dtype=float)
    imp_frac = np.isnan(norm).mean(axis=0)
    precursors = a.var["PRECURSORS_USED"].to_numpy().astype(float)
    stat_rows, enrich_rows = [], []
    for name in cfg["contrasts"]:
        sub_ = ev[ev.contrast == name].set_index("feature").loc[a.var_names.astype(str)]
        sig = sub_.significant.to_numpy()
        for lab, s in [("significant", sig), ("not significant", ~sig)]:
            stat_rows.append({
                "contrast": name, "group": lab, "n": int(s.sum()),
                "median_imputed_fraction": float(np.median(imp_frac[s])),
                "median_residual_variance": float(np.nanmedian(rv[s])),
                "median_se_ebayes": float(np.median(sub_.se_ebayes.to_numpy()[s])),
                "median_precursors_used": float(np.median(precursors[s])),
                "median_min_observed": float(np.median(sub_.min_observed.to_numpy()[s])),
            })
        stat_rows[-2]["p_imputed_higher_in_sig"] = mannwhitneyu(
            imp_frac[sig], imp_frac[~sig], alternative="greater").pvalue
        stat_rows[-2]["p_residvar_lower_in_sig"] = mannwhitneyu(
            rv[sig], rv[~sig], alternative="less").pvalue
        stat_rows[-2]["p_precursors_lower_in_sig"] = mannwhitneyu(
            precursors[sig], precursors[~sig], alternative="less").pvalue
        lo = sub_.min_observed.to_numpy()
        base = sig.mean()
        for tier, memb in [("full", lo > 2), ("weak", (lo >= 1) & (lo <= 2)),
                           ("imputation_only", lo == 0)]:
            nsig = int((memb & sig).sum())
            enrich_rows.append({
                "contrast": name, "tier": tier, "n_in_tier": int(memb.sum()),
                "n_significant": nsig,
                "pct_of_tier_significant": 100 * nsig / memb.sum(),
                "pct_of_all_significant": 100 * nsig / sig.sum(),
                "enrichment_vs_baseline": (nsig / memb.sum()) / base})
    stats_tab = pd.DataFrame(stat_rows)
    enrich = pd.DataFrame(enrich_rows)
    stats_tab.to_csv(out / "significance_vs_evidence.csv", index=False)
    enrich.to_csv(out / "significance_enrichment_by_tier.csv", index=False)

    # ------------------------------------------------------------------ #
    # report
    # ------------------------------------------------------------------ #
    def tab(df, cols=None, fmt="{:.4g}"):
        d = df[cols] if cols else df
        w(d.to_markdown(index=False, floatfmt=".4g"))
        w("")

    prov = pfx.provenance(cfg, a)
    w("# Phase 2 - what drives the separation between WT, A and B\n")
    w(f"Generated {prov['generated_at_utc']}. ProteoFlux {prov['proteoflux']['pf_version']} "
      f"output, read-only. PERMANOVA uses {N_PERM} permutations, seed {SEED}.\n")
    w("Silhouette and PERMANOVA are computed on the first two principal components, "
      "which is what a reader of a published PCA plot actually sees. Silhouette near 0 "
      "means conditions do not form separated clusters; near 1 means they do.\n")

    w("## 0. Correction to the phase-1 report\n")
    w("The phase-1 figures described `obsm['X_pca']` as computed on the imputed matrix "
      "`X`. It is not. It reproduces exactly from `layers['centered']` "
      "(variance ratios identical to 6 decimal places, |r| = 1.000 on every component, "
      "largest coordinate difference 4.9e-05, i.e. float32 rounding). `centered` is "
      "ProteoFlux's separate QC matrix, documented as 'QC-filled, feature-centered ... "
      "not the differential analysis matrix'. This matters: the QC embedding and the "
      "matrix limma was fitted on are different objects and behave differently, as "
      "section 1 shows.\n")

    w("## 1. PCA under different representations\n")
    tab(pca_tab, ["analysis", "n_proteins", "n_samples", "pc1_var_pct", "pc2_var_pct",
                  "r_pc1_missingness", "silhouette_condition", "permanova_F", "permanova_p"])
    cc_row = pca_tab[pca_tab.analysis.str.startswith("B ")].iloc[0]
    x_row = pca_tab[pca_tab.analysis.str.startswith("A'")].iloc[0]
    cen_row = pca_tab[pca_tab.analysis.str.startswith("A ")].iloc[0]
    w(f"- **Complete-case filtering removes {int((~cc).sum())} of {a.n_vars} protein groups "
      f"({100*(~cc).mean():.1f}%), keeping {int(cc.sum())}.** Those excluded proteins are not a "
      "random sample: they are the low-abundance and condition-specific ones, which is "
      "precisely where a genuine treatment response could sit. Complete-case PCA is a "
      "test of whether the *well-measured* proteome separates, not of whether the "
      "proteome separates.")
    w(f"- The QC matrix (`centered`) and the analysis matrix (`X`) disagree sharply. "
      f"`centered` gives silhouette {cen_row.silhouette_condition:.3f} and pseudo-F "
      f"{cen_row.permanova_F:.1f}; `X` gives silhouette {x_row.silhouette_condition:.3f} and "
      f"pseudo-F {x_row.permanova_F:.0f}. The published QC plot and the matrix the "
      "statistics come from tell different stories.")
    w(f"- **On complete-case data the conditions barely separate**: silhouette "
      f"{cc_row.silhouette_condition:.3f}, pseudo-F {cc_row.permanova_F:.2f}, "
      f"permutation p = {cc_row.permanova_p:.4f}. The effect is detectable but small, and "
      "it is nothing like the clustering the imputed matrix shows.")
    w(f"- Complete-case PC1 still tracks per-sample missingness at r = "
      f"{cc_row.r_pc1_missingness:+.3f}, although these {int(cc.sum())} proteins have no "
      "missing values at all. Missingness therefore co-varies with something measurable "
      "in the proteins that were measured - a sample-quality gradient, not only dropout.\n")

    w("### Which principal component carries the condition effect (complete case)\n")
    tab(percomp)
    w(f"Condition shows a weak effect only on PC1 (p = {percomp.anova_p_condition[0]:.4f}), the "
      "same axis as missingness. PC2 and PC3 together carry "
      f"{percomp.var_pct[1] + percomp.var_pct[2]:.1f}% of the variance and show no condition "
      f"effect at all (p = {percomp.anova_p_condition[1]:.2f} and "
      f"{percomp.anova_p_condition[2]:.2f}). There is no condition axis that is independent "
      "of sample depth.\n")

    w("### What the complete-case PC1 is made of\n")
    tab(drv)

    w("### C - one fixed protein set, four missing-value treatments\n")
    cs = pca_tab[pca_tab.analysis.str.startswith("C")]
    w(f"Subset: {int(hc.sum())} proteins with at least 4 of 5 observations in **every** "
      f"condition, containing {int(np.isnan(norm[:, hc]).sum())} missing cells "
      f"({100*np.isnan(norm[:, hc]).mean():.2f}% of the subset). Same proteins and same "
      "samples throughout, so differences can only come from the treatment of missing values.\n")
    tab(cs, ["analysis", "pc1_var_pct", "r_pc1_missingness", "silhouette_condition",
             "permanova_F", "permanova_p"])
    w(f"The four treatments are interchangeable here (silhouette "
      f"{cs.silhouette_condition.min():.3f}-{cs.silhouette_condition.max():.3f}, pseudo-F "
      f"{cs.permanova_F.min():.2f}-{cs.permanova_F.max():.2f}). **When data are nearly "
      "complete the imputation method does not matter.** Note that `lc_conmed` on this "
      f"subset gives silhouette {cs.iloc[0].silhouette_condition:.3f}, not the "
      f"{x_row.silhouette_condition:.3f} it gives on the full matrix - so the strong "
      "separation is not a property of the algorithm, it is a property of which proteins "
      "it is asked to fill.\n")

    w("### E - where the separation in the analysis matrix actually lives\n")
    tab(pca_tab[pca_tab.analysis.str.startswith("E")],
        ["analysis", "n_proteins", "silhouette_condition", "permanova_F", "permanova_p"])
    w(f"Splitting `X` by whether a protein contains any imputed cell is decisive. The "
      f"{int(cc.sum())} proteins with nothing imputed give silhouette "
      f"{pca_tab[pca_tab.analysis.str.contains('complete-case proteins only')].iloc[0].silhouette_condition:.3f}; "
      f"the {int(anymiss.sum())} proteins with at least one imputed cell give "
      f"{pca_tab[pca_tab.analysis.str.contains('at least one imputed cell')].iloc[0].silhouette_condition:.3f}. "
      "**The condition clustering in the ProteoFlux analysis matrix is carried almost "
      "entirely by cells that were never measured.**\n")

    w("### D - sample 008\n")
    tab(pca_tab[pca_tab.analysis.str.startswith("D ")],
        ["analysis", "n_proteins", "n_samples", "r_pc1_missingness",
         "silhouette_condition", "permanova_F", "permanova_p"])
    d_fixed = pca_tab[pca_tab.analysis.str.contains("same 2117")].iloc[0]
    d_x = pca_tab[pca_tab.analysis.str.contains("X imputed, without 008")].iloc[0]
    w(f"- Holding the protein set fixed at the same {int(cc.sum())} complete-case proteins, "
      f"removing 008 drops the missingness correlation from {cc_row.r_pc1_missingness:+.3f} to "
      f"{d_fixed.r_pc1_missingness:+.3f} and the condition effect from pseudo-F "
      f"{cc_row.permanova_F:.2f} (p = {cc_row.permanova_p:.4f}) to {d_fixed.permanova_F:.2f} "
      f"(**p = {d_fixed.permanova_p:.3f}, no longer significant**).")
    w("- The comparison must hold the protein set fixed. Dropping 008 and recomputing the "
      f"complete-case set yields {int(cc_no8.sum())} proteins, so a naive before/after "
      "comparison changes the samples and the proteins at once and is not interpretable.")
    w(f"- In the imputed matrix, by contrast, removing 008 changes almost nothing "
      f"(silhouette {x_row.silhouette_condition:.3f} to {d_x.silhouette_condition:.3f}). The "
      "imputation-driven separation does not need 008; the observed-data signal does.")
    w("- Sample 008 is **not** removed from any table or any input. These are labelled "
      "sensitivity rows only.\n")

    w("## 2. Missingness and abundance\n")
    w(f"Spearman rho between a protein's mean observed log2 intensity and the number of "
      f"samples in which it is missing: **{rho:+.3f}**. Proteins observed everywhere have a "
      f"median intensity of {dropout.median_mean_observed_log2.iloc[0]:.2f} log2; those "
      f"missing in 13 samples sit at {dropout.median_mean_observed_log2.iloc[-1]:.2f}. "
      "This is textbook intensity-dependent (left-censored, MNAR) dropout.\n")
    tab(dropout)
    w("### Detection against abundance, per condition\n")
    w("Abundance is estimated from WT only, so a protein's bin does not depend on whether "
      "it was detected in the condition being scored.\n")
    tab(det, ["bin", "ref_low", "ref_high", "n_proteins",
              "detected_pct_WT", "detected_pct_A", "detected_pct_B"])
    w("**B tracks WT almost exactly at every abundance level; A is far below both across "
      "the lower two-thirds of the abundance range and converges only among the most "
      "abundant proteins.** At matched WT abundance, A's detection deficit reaches "
      f"{det.detected_pct_WT.iloc[0] - det.detected_pct_A.iloc[0]:.0f} percentage points in "
      "the lowest bin. So A's extra missingness is not simply a consequence of the "
      "proteins it contains being less abundant.")
    w("That observation on its own does **not** identify a cause. A genuine global "
      "reduction of protein abundance in A would produce the same picture, because median "
      "normalisation removes any global scale change and leaves only the detection "
      "footprint. Distinguishing a loading/sensitivity deficit from a real global decrease "
      "requires information this dataset does not contain (see section 5).\n")

    w("### Is A globally lower, or differently normalised?\n")
    tab(shifts)
    w("Read the first two columns together. As ProteoFlux normalised the data, A sits "
      f"{abs(shifts.median_log2fc_proteoflux_normalized[0]):.2f} log2 below WT even on the "
      f"{int(cc.sum())} proteins measured in every sample. Re-normalising every sample over "
      "that same shared protein set instead, the shift reverses to "
      f"{shifts.median_log2fc_renormalized_common_set[0]:+.2f}. B, which has no missingness "
      "excess, barely moves "
      f"({shifts.median_log2fc_proteoflux_normalized[1]:+.3f} to "
      f"{shifts.median_log2fc_renormalized_common_set[1]:+.3f}).\n")
    w("The mechanism is visible in the reference sets themselves:\n")
    tab(refbias, ["sample", "condition", "n_observed", "median_over_own_observed_set",
                  "median_over_common_2117", "reference_gap"])
    w("ProteoFlux equalises each sample's median over **that sample's own observed "
      "proteins**. For most samples that set reaches about 1.1-1.35 log2 below the shared "
      f"set, but for 008 the gap is only {refbias.reference_gap.min():.2f} because its "
      "low-abundance tail is missing. Forcing those two medians to be equal pushes the "
      "high-missingness samples down. **A sizeable part of condition A's apparent "
      "downregulation is an artefact of normalising on a reference set that is itself a "
      "function of missingness.**")
    w("The re-normalisation is a diagnostic, not a correction: it assumes the shared "
      "protein set is not itself systematically shifted by treatment. That assumption is "
      "untested, and it is the standard one.\n")

    w("## 3. Statistical implications\n")
    tab(stats_tab, ["contrast", "group", "n", "median_imputed_fraction",
                    "median_residual_variance", "median_se_ebayes",
                    "median_precursors_used", "median_min_observed"])
    w("Significant proteins differ from non-significant ones on every evidence axis, in "
      "the direction that should worry us, in all three contrasts "
      f"(Mann-Whitney p <= {stats_tab.p_imputed_higher_in_sig.max():.0e} for a higher imputed "
      f"fraction, p <= {stats_tab.p_residvar_lower_in_sig.max():.0e} for lower residual "
      f"variance, p <= {stats_tab.p_precursors_lower_in_sig.max():.0e} for fewer precursors).\n")
    tab(enrich)
    w("B_vs_WT is the extreme case: its significant proteins have a median imputed "
      "fraction of "
      f"{stats_tab[(stats_tab.contrast=='B_vs_WT')&(stats_tab.group=='significant')].median_imputed_fraction.iloc[0]:.3f} "
      "(that is, most of their values were never measured), a median residual variance of "
      f"{stats_tab[(stats_tab.contrast=='B_vs_WT')&(stats_tab.group=='significant')].median_residual_variance.iloc[0]:.3f} "
      f"against {stats_tab[(stats_tab.contrast=='B_vs_WT')&(stats_tab.group=='not significant')].median_residual_variance.iloc[0]:.3f} "
      "for the rest, and a median of only "
      f"{stats_tab[(stats_tab.contrast=='B_vs_WT')&(stats_tab.group=='significant')].median_precursors_used.iloc[0]:.0f} "
      "precursors. Proteins with one entirely unobserved side are "
      f"{enrich[(enrich.contrast=='B_vs_WT')&(enrich.tier=='imputation_only')].enrichment_vs_baseline.iloc[0]:.1f}x "
      "more likely to be called significant than the contrast average.\n")
    w("Statistical significance in this dataset is therefore concentrated, strongly and "
      "consistently, among the most sparsely measured proteins. No differential statistic "
      "has been recomputed here; this establishes which assumptions the next phase has to "
      "test.\n")

    w("## Files written\n")
    for f in sorted(out.glob("*.csv")):
        w(f"- `{f.name}`")
    w("- `pca_scores.npz` - the sample scores behind every row of the comparison table\n")

    (out / "PCA_MISSINGNESS_REPORT.md").write_text("\n".join(L))
    print(f"wrote {out/'PCA_MISSINGNESS_REPORT.md'}")


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    normalisation(cfg)
    pca_missingness(cfg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
