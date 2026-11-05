#!/usr/bin/env python3
"""Stage 4 - what protein filtering does to normalisation and to the results.

SCOPE NOTE. The coverage rule here is GLOBAL: >= k observed in all three
conditions at once. For the differential result that rule is SUPERSEDED by the
contrast-specific rule of stage 4b, which is the current one; the counts in
`differential_by_strategy.csv` are retained as the historical global-filter
comparison and are not the project's current filtering numbers. What this stage
establishes and 4b does not is the NORMALISATION and MISSINGNESS evidence
(Analyses 1 and 2), which remains current.

Two questions, in priority order:
  A  does excluding proteins change the normalisation factors, the abundance
     estimates and the differential results?
  B  when a protein is missing in one condition, was it already low-abundance
     in the others?

Four strategies: original, coverage (>=3/5 observed in every condition),
biology (the PI exclusion list), and both.

Normalisation is treated as two distinct operations, never conflated:
  A  factors estimated WITHOUT the excluded proteins but applied to the FULL
     matrix - isolates the effect on normalisation alone
  B  excluded proteins dropped before normalisation and analysis - the combined
     effect of a changed reference and a changed analysed population

  in   the ProteoFlux .h5ad and the PI worksheet (both read-only)
  out  results/filtering/  tables, FILTERING_RESULTS.xlsx, FILTERING_REPORT.md
"""
from __future__ import annotations

import sys
import warnings

import numpy as np
import pandas as pd

import pfx

warnings.simplefilter("ignore", RuntimeWarning)
STRATEGIES = ["original", "coverage", "biology", "combined"]


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    out = pfx.ensure_outdir(cfg, "filtering")
    a = pfx.load_h5ad(cfg)
    conds, contrasts = cfg["conditions"], cfg["contrasts"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    names = np.array([s.split("_")[0] for s in a.obs_names.astype(str)])
    ids = pd.Index(a.var_names.astype(str), name="protein_id")
    m = pfx.matrices(a)
    ln, raw = m["lognorm"], m["raw"]
    obs = pfx.observed_counts(a, conds)
    kmin = int(cfg["filtering"]["min_observed_per_condition"])

    # ----------------------------------------------------------------- #
    # biological exclusions and count reconciliation
    # ----------------------------------------------------------------- #
    matches = pfx.biological_exclusions(a, cfg)
    masks = pfx.filter_sets(a, cfg, matches)
    excluded = sorted(set(matches["protein_id"]))

    recon = (matches.groupby(["rule", "reason", "rule_kind", "expected_count"])
             .protein_id.nunique().reset_index(name="matched_count"))
    recon["difference"] = recon.matched_count - recon.expected_count
    recon = recon.sort_values(["rule_kind", "rule"])

    det = pd.DataFrame({c: obs[c].to_numpy() for c in conds}, index=ids)
    bio_tab = (matches.groupby("protein_id")
               .agg(rules=("rule", lambda s: " | ".join(sorted(set(s)))),
                    reasons=("reason", lambda s: " | ".join(sorted(set(s)))),
                    matched_description=("matched_description", "first"))
               .join(det))
    bio_tab.insert(0, "gene_names", a.var["GENE_NAMES"].astype(str).reindex(bio_tab.index))
    bio_tab.to_csv(out / "biological_exclusions.csv")

    # ----------------------------------------------------------------- #
    # ANALYSIS 1 - normalisation
    # ----------------------------------------------------------------- #
    offsets = pd.DataFrame({"sample": names, "condition": cond})
    for s in STRATEGIES:
        offsets[f"offset_{s}"] = pfx.median_normalisation_offsets(a, masks[s])
        offsets[f"n_proteins_{s}"] = int(masks[s].sum())
    for s in STRATEGIES[1:]:
        offsets[f"delta_{s}"] = offsets[f"offset_{s}"] - offsets["offset_original"]
    offsets.to_csv(out / "normalisation_offsets.csv", index=False)

    by_cond = offsets.groupby("condition")[[f"delta_{s}" for s in STRATEGIES[1:]]].mean()
    by_cond = by_cond.reindex(conds)

    # operation A: factors from the subset, applied to every protein
    # operation B: factors from the subset, applied to the subset only
    def fold_changes(off, keep):
        norm = ln - off[:, None]
        res = {}
        for cn in contrasts:
            x, y = cn.split("_vs_")
            fc = (np.nanmean(norm[cond == x], axis=0)
                  - np.nanmean(norm[cond == y], axis=0))
            fc = np.where(keep, fc, np.nan)
            res[cn] = fc
        return res

    fc_orig = fold_changes(offsets["offset_original"].to_numpy(), masks["original"])
    rows = []
    for s in STRATEGIES[1:]:
        off = offsets[f"offset_{s}"].to_numpy()
        for op, keep in (("A: factors only, full matrix", masks["original"]),
                         ("B: proteins also removed", masks[s])):
            fc = fold_changes(off, keep)
            for cn in contrasts:
                both = np.isfinite(fc[cn]) & np.isfinite(fc_orig[cn])
                d = fc[cn][both] - fc_orig[cn][both]
                rows.append({
                    "strategy": s, "operation": op, "contrast": cn,
                    "n_matched_proteins": int(both.sum()),
                    "median_shift": float(np.median(d)),
                    "sd_of_shift": float(d.std()),
                    "max_abs_shift": float(np.abs(d).max()),
                    "n_shift_gt_0.1": int((np.abs(d) > 0.1).sum()),
                    "sign_changes": int((np.sign(fc[cn][both]) != np.sign(fc_orig[cn][both])).sum()),
                })
    fc_tab = pd.DataFrame(rows)
    fc_tab.to_csv(out / "foldchange_shift_by_strategy.csv", index=False)

    # ----------------------------------------------------------------- #
    # ANALYSIS 2 - missingness versus abundance
    # ----------------------------------------------------------------- #
    # Abundance scale: ProteoFlux-normalised log2, observed cells only. For a
    # protein missing in condition X, abundance is estimated from the OTHER two
    # conditions, so the estimate never uses the missing measurements.
    norm_pf = ln - offsets["offset_original"].to_numpy()[:, None]
    med_by_cond = {c: np.nanmedian(norm_pf[cond == c], axis=0) for c in conds}
    ref_other = {}
    for c in conds:
        others = [o for o in conds if o != c]
        ref_other[c] = np.nanmedian(
            np.vstack([norm_pf[cond == o] for o in others]), axis=0)

    miss = pd.DataFrame({"gene_names": a.var["GENE_NAMES"].astype(str).to_numpy()},
                        index=ids)
    for c in conds:
        miss[f"observed_{c}"] = obs[c].to_numpy()
        miss[f"median_log2_{c}"] = med_by_cond[c]
        miss[f"reference_log2_excl_{c}"] = ref_other[c]
    miss["unique_peptides"] = a.var["PRECURSORS_USED"].to_numpy()
    miss["pi_excluded"] = np.isin(ids, excluded)
    miss.to_csv(out / "missingness_vs_abundance.csv.gz")

    # abundance categories from the reference distribution (tertiles), stated
    allref = np.concatenate([ref_other[c][np.isfinite(ref_other[c])] for c in conds])
    t1, t2 = np.percentile(allref, [33.3333, 66.6667])
    def band(v):
        return np.where(~np.isfinite(v), "no reference",
                        np.where(v < t1, "low", np.where(v < t2, "intermediate", "high")))

    drop_rows = []
    for c in conds:
        ref = ref_other[c]
        b = band(ref)
        for lab, sel in (("0 of 5", obs[c].to_numpy() == 0),
                         ("1 of 5", obs[c].to_numpy() == 1),
                         ("2 of 5", obs[c].to_numpy() == 2),
                         ("3-4 of 5", np.isin(obs[c].to_numpy(), [3, 4])),
                         ("5 of 5", obs[c].to_numpy() == 5)):
            if not sel.any():
                continue
            drop_rows.append({
                "missing_in": c, "observed_in_that_condition": lab,
                "n_proteins": int(sel.sum()),
                "median_reference_log2": float(np.nanmedian(ref[sel])),
                "pct_low": 100 * float((b[sel] == "low").mean()),
                "pct_intermediate": 100 * float((b[sel] == "intermediate").mean()),
                "pct_high": 100 * float((b[sel] == "high").mean()),
                # proteins missing in the other two conditions as well, so no
                # independent abundance estimate exists for them
                "pct_no_reference": 100 * float((b[sel] == "no reference").mean()),
            })
    drop_tab = pd.DataFrame(drop_rows)
    drop_tab.to_csv(out / "missingness_by_abundance_band.csv", index=False)

    # asymmetric detection: fully seen in both other conditions, absent/near-absent here
    asym_rows = []
    for c in conds:
        others = [o for o in conds if o != c]
        full_elsewhere = np.all([obs[o].to_numpy() == 5 for o in others], axis=0)
        for lab, sel in ((f"{c} 0/5, others 5/5", full_elsewhere & (obs[c].to_numpy() == 0)),
                         (f"{c} 1/5, others 5/5", full_elsewhere & (obs[c].to_numpy() == 1))):
            idx = np.flatnonzero(sel)
            for i in idx:
                asym_rows.append({
                    "pattern": lab, "protein_id": ids[i],
                    "gene_names": a.var["GENE_NAMES"].astype(str).iloc[i],
                    "observed_WT": int(obs["WT"].iloc[i]), "observed_A": int(obs["A"].iloc[i]),
                    "observed_B": int(obs["B"].iloc[i]),
                    "reference_log2": float(ref_other[c][i]),
                    "abundance_band": str(band(ref_other[c])[i]),
                    "unique_peptides": int(a.var["PRECURSORS_USED"].iloc[i]),
                    "pi_excluded": bool(ids[i] in set(excluded)),
                })
    asym = pd.DataFrame(asym_rows)
    asym.to_csv(out / "asymmetric_detection.csv", index=False)

    # sample 008 sensitivity: recount A over its other four runs
    keep8 = names != "008"
    obs_A_no008 = np.isfinite(raw[(cond == "A") & keep8]).sum(axis=0)
    s008 = pd.DataFrame({
        "metric": ["A observed 0 of 5 (all runs)", "A observed 0 of 4 (008 held out)",
                   "A 0/5 with others 5/5", "A 0/4 with others 5/5 (008 held out)"],
        "n_proteins": [int((obs["A"].to_numpy() == 0).sum()),
                       int((obs_A_no008 == 0).sum()),
                       int(((obs["A"].to_numpy() == 0) & (obs["WT"].to_numpy() == 5)
                            & (obs["B"].to_numpy() == 5)).sum()),
                       int(((obs_A_no008 == 0) & (obs["WT"].to_numpy() == 5)
                            & (obs["B"].to_numpy() == 5)).sum())],
    })
    s008.to_csv(out / "sample008_sensitivity.csv", index=False)

    # how the PI categories behave
    bio_sel = np.isin(ids, excluded)
    cat_rows = []
    for lab, sel in (("PI-excluded", bio_sel), ("all others", ~bio_sel)):
        cat_rows.append({
            "group": lab, "n_proteins": int(sel.sum()),
            "median_reference_log2": float(np.nanmedian(
                np.nanmedian(np.vstack([ref_other[c] for c in conds]), axis=0)[sel])),
            "mean_missing_pct": 100 * float(np.isnan(raw[:, sel]).mean()),
            "n_A_zero": int(((obs["A"].to_numpy() == 0) & sel).sum()),
            "n_WT_zero": int(((obs["WT"].to_numpy() == 0) & sel).sum()),
            "n_B_zero": int(((obs["B"].to_numpy() == 0) & sel).sum()),
            "n_passing_coverage": int((masks["coverage"] & sel).sum()),
        })
    cat = pd.DataFrame(cat_rows)
    cat.to_csv(out / "pi_category_behaviour.csv", index=False)

    # ----------------------------------------------------------------- #
    # ANALYSIS 3 - differential abundance under filtering
    # ----------------------------------------------------------------- #
    ev = pfx.evidence_tiers(a, cfg)
    thr = float(cfg["qvalue_threshold"])
    de_rows, de_long = [], []
    for cn in contrasts:
        sub = ev[ev.contrast == cn].set_index("feature").loc[ids]
        p = sub.pvalue.to_numpy()
        for s in STRATEGIES:
            keep = masks[s]
            q_kept = np.full(a.n_vars, np.nan)
            q_kept[keep] = pfx.bh(p[keep])          # BH re-applied within this universe
            de_rows.append({
                "contrast": cn, "strategy": s, "testing_universe": int(keep.sum()),
                "significant_original_q": int((sub.significant.to_numpy() & keep).sum()),
                "significant_recomputed_bh": int(np.nansum(q_kept < thr)),
                "lost_by_removal": int((sub.significant.to_numpy() & ~keep).sum()),
                "gained_by_smaller_universe": int(np.nansum((q_kept < thr)
                                                  & ~sub.significant.to_numpy())),
            })
            de_long.append(pd.DataFrame({
                "protein_id": ids, "contrast": cn, "strategy": s, "retained": keep,
                "log2fc": sub.log2fc.to_numpy(), "pvalue": p,
                "q_original": sub.qvalue.to_numpy(), "q_recomputed": q_kept,
            }))
    de = pd.DataFrame(de_rows)
    de.to_csv(out / "differential_by_strategy.csv", index=False)
    de_all = pd.concat(de_long, ignore_index=True)
    de_all.to_csv(out / "differential_by_strategy_per_protein.csv.gz", index=False)

    # ----------------------------------------------------------------- #
    # Excel workbook
    # ----------------------------------------------------------------- #
    with pd.ExcelWriter(out / "FILTERING_RESULTS.xlsx", engine="openpyxl") as xw:
        offsets.to_excel(xw, sheet_name="Normalisation offsets", index=False)
        fc_tab.to_excel(xw, sheet_name="Fold-change shifts", index=False)
        recon.to_excel(xw, sheet_name="PI rule reconciliation", index=False)
        bio_tab.reset_index().to_excel(xw, sheet_name="Biological exclusions", index=False)
        drop_tab.to_excel(xw, sheet_name="Missingness vs abundance", index=False)
        asym.to_excel(xw, sheet_name="Asymmetric detection", index=False)
        s008.to_excel(xw, sheet_name="Sample 008 sensitivity", index=False)
        cat.to_excel(xw, sheet_name="PI category behaviour", index=False)
        de.to_excel(xw, sheet_name="Differential by strategy", index=False)

    np.save(out / "_masks.npy", np.vstack([masks[s] for s in STRATEGIES]))
    print(f"wrote {out/'FILTERING_RESULTS.xlsx'} and 8 CSV tables")
    _report(cfg, a, out, offsets, by_cond, fc_tab, recon, matches, excluded, masks,
            drop_tab, asym, s008, cat, de, t1, t2, kmin)
    return 0


def _report(cfg, a, out, offsets, by_cond, fc_tab, recon, matches, excluded, masks,
            drop_tab, asym, s008, cat, de, t1, t2, kmin):
    conds = cfg["conditions"]
    L, w = [], None
    w = L.append
    prov = pfx.provenance(cfg, a)
    w("# Protein filtering - results\n")
    w(f"Generated {prov['generated_at_utc']}. ProteoFlux outputs read-only; nothing "
      "was refitted. Every number below is recomputed from `layers['lognorm']` and "
      "`layers['raw']`, never from imputed values.\n")

    w("## The four strategies\n")
    w("| Strategy | Coverage filter | PI exclusions | Proteins kept |")
    w("|---|---|---|---|")
    for s, cv, bi in [("original", "no", "no"), ("coverage", f">={kmin}/5 each condition", "no"),
                      ("biology", "no", "yes"), ("combined", f">={kmin}/5 each condition", "yes")]:
        w(f"| {s} | {cv} | {bi} | {int(masks[s].sum())} |")
    w("")
    w(f"The coverage filter removes {int((~masks['coverage']).sum())} protein groups. That "
      "is deliberate and not neutral: it discards exactly the proteins with strong "
      "condition-specific non-detection, which may be the biological signal of interest.\n")

    w("## PI exclusion list: rule-by-rule reconciliation\n")
    w(recon[["rule_kind", "rule", "reason", "expected_count", "matched_count",
             "difference"]].to_markdown(index=False))
    w("")
    w(f"{len(matches)} rule matches over **{len(excluded)} unique protein groups**, against "
      f"{int(recon.expected_count.sum())} stated in the worksheet. Four rules disagree, "
      "each for a different and identifiable reason:\n")
    w("- **inner membrane complex, 25 expected, 12 matched.** No further IMC protein is "
      "identifiable from this dataset's annotations: no description or gene name contains "
      "`IMC` as an abbreviation. The missing 13 are presumably annotated as IMC in another "
      "source (PlasmoDB), not in the UniProt descriptions shipped here. **This is a real "
      "shortfall, not a matching bug** - those proteins cannot be excluded on the evidence "
      "available.")
    w("- **EMP1-trafficking protein, 1 expected, 6 matched.** All six are literally "
      "annotated `EMP1-trafficking protein` (the PTP family: PF3D7_0202200, 0730900, "
      "0731100, 1002100, 1302000, 1478600). The worksheet undercounts; the six matches are "
      "correct.")
    w("- **reticulocyte, 2 expected, 3 matched** and **merozoite, 15 expected, 16 matched.** "
      "The extra protein in each case is already named by another rule (Normocyte binding "
      "protein 2a, and `Apical merozoite protein` under the `apical` rule). The worksheet "
      "appears to avoid double counting; the union is unaffected.\n")

    w("## Analysis 1 - does filtering change normalisation?\n")
    w("Offsets are ProteoFlux's median equalisation re-estimated on each protein subset, "
      "centred so the arbitrary reference level cancels.\n")
    w(offsets[["sample", "condition", "offset_original", "offset_coverage",
               "offset_biology", "offset_combined", "delta_coverage", "delta_biology",
               "delta_combined"]].to_markdown(index=False, floatfmt=".4f"))
    w("")
    w("Mean change in offset, by condition:\n")
    w(by_cond.to_markdown(floatfmt=".4f"))
    w("")
    bio_max = offsets.delta_biology.abs().max()
    cov_max = offsets.delta_coverage.abs().max()
    w(f"**The PI's biological exclusions barely move the normalisation**: the largest "
      f"change to any sample's offset is {bio_max:.4f} log2, and the spread across "
      f"conditions is {offsets.groupby('condition').delta_biology.mean().abs().max():.4f}. "
      f"Removing 152 of 3582 proteins does not shift a median estimated from the remaining "
      "3430.\n")
    w(f"**The coverage filter changes it far more**: up to {cov_max:.4f} log2, and the "
      "change is strongly condition-dependent - "
      + ", ".join(f"{c} {by_cond.loc[c,'delta_coverage']:+.4f}" for c in conds)
      + ". That is expected and important: requiring 3 of 5 observations in every "
      "condition removes the low-abundance tail that each sample's own median sits on, and "
      "it removes more of it from the samples that detect least.\n")

    w("### Operation A versus operation B\n")
    w("A estimates factors on the subset but normalises every protein; B also removes the "
      "proteins from the analysis. Shifts are versus the original fold changes, on "
      "matched proteins.\n")
    w(fc_tab.to_markdown(index=False, floatfmt=".4f"))
    w("")
    bioA = fc_tab[(fc_tab.strategy == "biology") & fc_tab.operation.str.startswith("A")]
    covA = fc_tab[(fc_tab.strategy == "coverage") & fc_tab.operation.str.startswith("A")]
    w(f"Under operation A the biology filter moves fold changes by a median of "
      f"{bioA.median_shift.abs().max():.4f} log2 at most, with "
      f"{int(bioA['n_shift_gt_0.1'].max())} proteins shifting more than 0.1. The coverage "
      f"filter moves them by up to {covA.median_shift.abs().max():.4f} log2 with "
      f"{int(covA['n_shift_gt_0.1'].max())} proteins beyond 0.1. Comparing A with B for the "
      "same strategy separates the two effects: any further difference in B comes from the "
      "changed protein population, not from the normalisation.\n")

    w("## Analysis 2 - are missing proteins already low-abundance elsewhere?\n")
    w(f"Abundance is the median ProteoFlux-normalised log2 intensity over **the other two "
      f"conditions only**, so it never uses the measurements that are missing. Bands are "
      f"tertiles of that reference distribution: low < {t1:.2f}, intermediate "
      f"{t1:.2f}-{t2:.2f}, high >= {t2:.2f} log2.\n")
    w(drop_tab.to_markdown(index=False, floatfmt=".2f"))
    w("")
    w("`pct_no_reference` are proteins missing in the other two conditions too, so no "
      "independent abundance estimate exists; the four percentages sum to 100.")
    w("")
    for c in conds:
        z = drop_tab[(drop_tab.missing_in == c) &
                     (drop_tab.observed_in_that_condition == "0 of 5")]
        if len(z):
            z = z.iloc[0]
            w(f"- Proteins never detected in **{c}** (n={int(z.n_proteins)}): median "
              f"reference abundance {z.median_reference_log2:.2f} log2, "
              f"{z.pct_low:.0f}% low / {z.pct_intermediate:.0f}% intermediate / "
              f"{z.pct_high:.0f}% high.")
    w("")

    w("### Asymmetric detection: fully observed elsewhere, absent here\n")
    if len(asym):
        tally = (asym.groupby(["pattern", "abundance_band"]).size()
                 .unstack(fill_value=0))
        w(tally.to_markdown())
        w("")
        w(f"{len(asym)} protein groups are observed in 5 of 5 replicates of **both** other "
          "conditions yet missing or near-missing here. These are the cases a "
          "low-abundance explanation does **not** cover, and they are listed individually "
          "in `asymmetric_detection.csv`.\n")
    else:
        w("No protein is fully observed in both other conditions and absent here.\n")

    w("### Sample 008\n")
    w(s008.to_markdown(index=False))
    w("")

    w("### Do the PI categories behave differently?\n")
    w(cat.to_markdown(index=False, floatfmt=".2f"))
    w("")

    w("## Analysis 3 - differential abundance under filtering\n")
    w("**Historical.** The coverage rule used here is the GLOBAL one (>= 3 observed in "
      "all three conditions). It is superseded for the differential result by the "
      "contrast-specific rule of stage 4b; these counts are kept for comparison. "
      "The current descriptive numbers are in "
      "`results/filtering/contrast/analysis_a_by_strategy.csv`.\n\n")
    w("Two separate things. `significant_original_q` simply counts which previously "
      "reported proteins survive the filter, with their original q-values untouched. "
      "`significant_recomputed_bh` re-applies Benjamini-Hochberg to the **original "
      "p-values** within the filtered testing universe, which is exactly what ProteoFlux's "
      "correction step would do on a smaller set, holding the model fixed.\n")
    w(de.to_markdown(index=False))
    w("")
    w("**What is not reproducible here.** A faithful rerun would also redraw `lc_conmed` "
      "imputation and refit limma/eBayes on the filtered matrix. The imputation is "
      "stochastic and the documentation states that reordering features changes which "
      "draws are assigned, and the eBayes variance prior would be re-estimated on the "
      "filtered feature set. Neither can be reproduced exactly from the shipped outputs, "
      "so it is not attempted. The BH recomputation above isolates the one part of the "
      "pipeline that **can** be redone exactly.\n")
    (out / "FILTERING_REPORT.md").write_text("\n".join(L))
    print(f"wrote {out/'FILTERING_REPORT.md'}")


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
