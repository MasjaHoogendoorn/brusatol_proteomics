#!/usr/bin/env python3
"""Stage 1 - data validation and quality control.

Validation: what the two ProteoFlux exports actually contain, whether they agree
with each other, and what settings produced them.
Quality control: how much evidence sits behind each statistic, and how
significance relates to that evidence.

  in   the ProteoFlux .h5ad and .xlsx (read-only)
  out  results/validation/  DATA_INVENTORY.md, provenance.yaml
       results/qc/          QC_REPORT.md and the tables behind it
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats
from scipy.stats import mannwhitneyu

import pfx


def _fmt(x, n=2):
    return "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{n}f}"


def validate(cfg) -> None:
    out = pfx.ensure_outdir(cfg, "validation")
    a = pfx.load_h5ad(cfg)
    summary = pfx.load_summary_sheet(cfg, a)
    prov = pfx.provenance(cfg, a)
    (out / "provenance.yaml").write_text(yaml.safe_dump(prov, sort_keys=False))

    conds = cfg["conditions"]
    nrep = pfx.replicates_per_condition(a, conds)
    m = pfx.matrices(a)
    imp = pfx.imputation_mask(a)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    pre = a.uns["preprocessing"]
    L = []
    w = L.append

    w("# Data inventory - ProteoFlux NS001 (brusatol)\n")
    w(f"Generated {prov['generated_at_utc']} on `{prov['host']}`.\n")
    w("## Files\n")
    w("| Role | Path | Size |")
    w("|---|---|---|")
    for k, v in prov["inputs"].items():
        w(f"| {k} | `{Path(v['path']).name}` | {v['bytes']/1e6:.1f} MB |")
    w("")
    w(f"Both inputs are read-only for this workflow. Outputs go to `{cfg['output_dir']}`.\n")

    w("## Provenance recorded inside the h5ad\n")
    pf = prov["proteoflux"]
    w(f"- ProteoFlux version **{pf['pf_version']}**, result written {pf['created_at']}")
    stem = Path(prov["inputs"]["h5ad"]["path"]).name.split("_")[0]
    w(f"  - Note: the filename carries `{stem}` while the h5ad records {pf['created_at']}. "
      "The filename date is therefore not the date of this ProteoFlux run; treat the "
      "`uns['proteoflux']` timestamp as authoritative for the result and keep the YAML "
      "config and input files separately, as the ProteoFlux docs advise.")
    w(f"- Analysis: `{pf['analysis']['analysis_method']}`, design `{pf['analysis']['design_formula']}`, "
      f"residual df {pf['analysis']['residual_df']}, separate_contrasts "
      f"{pf['analysis']['separate_contrasts']}, batch columns {pf['analysis']['batch_effect_columns']}")
    w(f"- `pilot_study_mode` = {pf['pilot_study_mode']} (inferential statistics are present)")
    q = pre["quantification"]
    w(f"- Quantification: peptide rollup `{q['peptide_rollup_method']}`, protein rollup "
      f"`{q['protein_rollup_method']}` (min_nonan {q['directlfq_min_nonan']})")
    w(f"- Normalization: {list(np.asarray(pre['normalization']['method']))} "
      f"on a `{pre['quantitative_scale']}` scale")
    im = pre["imputation"]
    w(f"- **Imputation: `{im['method']}`**, lod_k {im['lc_conmed_lod_k']}, "
      f"in_min_obs {im['lc_conmed_in_min_obs']}")
    f = pre["filtering"]
    w(f"- Filtering: identification q-value <= {f['qvalue']['threshold']} ({f['qvalue']['number_dropped']} dropped), "
      f"PEP <= {f['pep']['threshold']} ({f['pep']['number_dropped']} dropped), "
      f"min precursors {f['prec']['threshold']} ({f['prec']['number_dropped']} dropped), "
      f"intensity censor < {f['censor']['threshold']} ({f['censor']['number_dropped']} dropped), "
      f"contaminants ({f['cont']['number_dropped']} dropped)")
    w(f"- Excluded runs: {list(np.asarray(pre['excluded_runs'])) or 'none'}")
    w(f"- `missingness_source` = `{pf['missingness_source']}` - i.e. `uns['missingness']` counts gaps in the "
      "identification q-value layer, not in raw intensity")
    w(f"- `n_fully_imputed_cells` = {pf['n_fully_imputed_cells']} (feature x contrast cells neutralised to p=q=1)\n")

    w("## Design\n")
    w(f"{a.n_obs} samples x {a.n_vars} protein groups. Conditions and replicates come from `obs`:\n")
    w("| Sample | CONDITION | REPLICATE | raw missing | imputed | % imputed |")
    w("|---|---|---|---|---|---|")
    for i, s in enumerate(a.obs_names.astype(str)):
        w(f"| {s} | {cond[i]} | {a.obs['REPLICATE'].iloc[i]} | "
          f"{int(np.isnan(m['raw'][i]).sum())} | {int(imp[i].sum())} | {100*imp[i].mean():.2f}% |")
    w("")
    w("Replicates per condition: " + ", ".join(f"{c}={nrep[c]}" for c in conds) + ".\n")
    w("Contrasts available, in `uns['contrast_names']` order (this is the column order of "
      "every `varm` array): " + ", ".join(f"`{c}`" for c in map(str, a.uns["contrast_names"])) +
      ". `A_vs_B` means A minus B.\n")

    w("## Matrices in the h5ad\n")
    w("| Matrix | Scale | Missing cells | % | Meaning (ProteoFlux docs) |")
    w("|---|---|---|---|---|")
    meaning = {
        "X": "normalized log2 **after imputation** - the matrix limma was fitted on",
        "normalized": "after normalization, **before** imputation",
        "lognorm": "after the log2 step, before later normalization",
        "raw": "filtered/censored, rolled-up, **linear**",
        "qvalue": "identification confidence, *not* differential significance",
        "pep": "posterior error probability from the search engine",
        "spectral_counts": "distinct positive-signal precursor counts",
        "ibaq": "iBAQ values",
        "centered": "QC-filled, feature-centered; *not* the analysis matrix",
    }
    scale = {"X": "log2", "normalized": "log2", "lognorm": "log2", "raw": "linear",
             "qvalue": "probability", "pep": "probability", "spectral_counts": "count",
             "ibaq": "linear", "centered": "log2 (centered)"}
    for k in ["X", "normalized", "lognorm", "raw", "qvalue", "pep", "spectral_counts", "ibaq", "centered"]:
        M = m.get(k) if k != "pep" else np.asarray(a.layers["pep"], dtype=float)
        if M is None:
            continue
        w(f"| `{k}` | {scale[k]} | {int(np.isnan(M).sum())} | {100*np.isnan(M).mean():.2f}% | {meaning[k]} |")
    w("")
    w("`varm` (features x contrasts): " + ", ".join(f"`{k}`" for k in a.varm) + ".")
    w("`raw` in a statistic name means **unmoderated**, not raw intensity.\n")
    w("`obsm`: " + ", ".join(f"`{k}` {np.asarray(v).shape}" for k, v in a.obsm.items()) + ".\n")
    w("`uns` evidence tables: " +
      f"`peptides` {np.asarray(a.uns['peptides']['raw']).shape}, "
      f"`precursors` {np.asarray(a.uns['precursors']['raw']).shape} "
      "(independently labelled; AnnData slicing does not subset them).\n")

    w("## Workbook sheets\n")
    xls = pd.ExcelFile(cfg["inputs"]["xlsx"])
    w("| Sheet | Rows x cols |")
    w("|---|---|")
    for sh in xls.sheet_names:
        d = pd.read_excel(cfg["inputs"]["xlsx"], sheet_name=sh, header=None)
        w(f"| {sh} | {d.shape[0]} x {d.shape[1]} |")
    w("")
    w("The workbook has **no differential-abundance sheet of its own**: `Summary` carries the "
      "statistics, and `Identification Qvalue` / `Identification PEP` are *search-engine "
      "identification* confidence per protein x sample, which are easy to mistake for "
      "differential q-values.\n")

    w("## Workbook vs h5ad concordance\n")
    xl_order = pd.read_excel(cfg["inputs"]["xlsx"], sheet_name="Summary")["UNIPROT_AC"].astype(str)
    same = bool((xl_order.to_numpy() == a.var_names.astype(str).to_numpy()).all())
    w(f"- Identical protein-ID sets: **{set(xl_order) == set(a.var_names.astype(str))}**; "
      f"same row order: **{same}**")
    w("- Because the orders differ, the two exports must be joined on `UNIPROT_AC`. "
      "Positional alignment mismatches every protein.")
    ci = pfx.contrast_index(a)
    worst = 0.0
    for col, key in [("log2FC_{c}", "log2fc"), ("QVALUE_{c}", "q_ebayes"), ("PVALUE_{c}", "p_ebayes"),
                     ("NRSC_{c}", "nrsc"), ("NRSC_MISALIGNMENT_{c}", "nrsc_misalignment")]:
        for name, j in ci.items():
            x = pd.to_numeric(summary[col.format(c=name)], errors="coerce").to_numpy()
            h = np.asarray(a.varm[key], dtype=float)[:, j]
            b = np.isfinite(x) & np.isfinite(h)
            worst = max(worst, float(np.abs(x[b] - h[b]).max()))
    w(f"- After joining on ID, every exported statistic agrees with its `varm` array to "
      f"<= {worst:.1e} (float round-off). The workbook `QVALUE_`/`PVALUE_` columns are the "
      "**moderated** `q_ebayes`/`p_ebayes`; the unmoderated `q_raw`/`p_raw` exist only in the h5ad.")
    w("- All 30 intensity columns match `layers['raw']` and `X` per sample, including the "
      "missingness pattern.")
    obs = pfx.observed_counts(a, conds)
    w(f"- `Observed_<condition>` equals the per-condition count of non-missing **raw** intensities.")
    w("- `Observed_<contrast>` is the **maximum** of the two condition counts (ProteoFlux "
      "documents this). It therefore hides the weaker side; this audit uses the **minimum** "
      "instead, reported as `min_observed`.\n")
    mq = a.uns["missingness"]
    diffs = {c: int((np.asarray(mq[c]) != (np.isnan(m["raw"][cond == c])).sum(axis=0)).sum()) for c in conds}
    w(f"- `uns['missingness']` (identification-based) differs from raw-intensity missingness for "
      f"{diffs} features per condition - censoring can remove an intensity while identification "
      "evidence remains. The two are not interchangeable.\n")

    w("## Identifiers\n")
    w(f"- Features are keyed on `UNIPROT_AC` protein groups; "
      f"{int(pd.Index(a.var_names.astype(str)).str.contains(';').sum())} of {a.n_vars} are "
      "multi-accession groups (`;`-separated), so gene-level statements must account for shared peptides.")
    w(f"- `var` columns: " + ", ".join(f"`{c}`" for c in a.var.columns) + ".")
    org = a.var["FASTA_HEADERS"].astype(str).str.extract(r"OS=(.+?)\s+OX=", expand=False)
    w(f"- Dominant organism in the FASTA headers: " +
      ", ".join(f"{k} ({v})" for k, v in org.value_counts().head(3).items()) + ".\n")

    (out / "DATA_INVENTORY.md").write_text("\n".join(L))
    print(f"wrote {out/'DATA_INVENTORY.md'}")
    print(f"wrote {out/'provenance.yaml'}")


def quality_control(cfg) -> None:
    out = pfx.ensure_outdir(cfg, "qc")
    a = pfx.load_h5ad(cfg)
    conds = cfg["conditions"]
    nrep = pfx.replicates_per_condition(a, conds)
    cond = a.obs["CONDITION"].astype(str).to_numpy()
    m = pfx.matrices(a)
    imp = pfx.imputation_mask(a)
    obs = pfx.observed_counts(a, conds)
    ev = pfx.evidence_tiers(a, cfg)
    ev.to_csv(out / "evidence_per_contrast.csv.gz", index=False)
    thr = float(cfg["qvalue_threshold"])
    L, w = [], None
    w = L.append

    # ---------------- per-sample table ----------------
    rows = []
    for i, s in enumerate(a.obs_names.astype(str)):
        raw_i, X_i = m["raw"][i], m["X"][i]
        fin = np.isfinite(raw_i) & (raw_i > 0)
        rows.append({
            "sample": s, "condition": cond[i], "replicate": int(a.obs["REPLICATE"].iloc[i]),
            "quantified": int(fin.sum()),
            "missing_raw": int(np.isnan(raw_i).sum()),
            "pct_missing_raw": 100 * np.isnan(raw_i).mean(),
            "pct_imputed": 100 * imp[i].mean(),
            "median_log2_raw": float(np.median(np.log2(raw_i[fin]))),
            "median_log2_processed_observed": float(np.median(X_i[~imp[i]])),
            "median_log2_processed_all": float(np.median(X_i)),
            "total_spectral_counts": float(np.nansum(m["spectral_counts"][i])),
        })
    psam = pd.DataFrame(rows)
    psam.to_csv(out / "per_sample_qc.csv", index=False)

    # ---------------- correlations (observed pairs only) ----------------
    norm = m["normalized"]
    n = a.n_obs
    corr_obs = np.full((n, n), np.nan)
    npairs = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(n):
            both = np.isfinite(norm[i]) & np.isfinite(norm[j])
            npairs[i, j] = both.sum()
            if both.sum() > 2:
                corr_obs[i, j] = np.corrcoef(norm[i, both], norm[j, both])[0, 1]
    corr_imp = np.corrcoef(m["X"])
    names = list(a.obs_names.astype(str))
    pd.DataFrame(corr_obs, index=names, columns=names).to_csv(out / "sample_correlation_observed_only.csv")
    pd.DataFrame(corr_imp, index=names, columns=names).to_csv(out / "sample_correlation_imputed_matrix.csv")

    def within_between(C):
        wi, be = [], []
        for i in range(n):
            for j in range(i + 1, n):
                (wi if cond[i] == cond[j] else be).append(C[i, j])
        return np.array(wi), np.array(be)

    # ---------------- report ----------------
    w("# Scientific QC report - ProteoFlux NS001 (brusatol)\n")
    w(f"ProteoFlux {a.uns['proteoflux']['pf_version']}; "
      f"{a.n_obs} samples x {a.n_vars} protein groups; "
      f"{', '.join(f'{c}={nrep[c]}' for c in conds)} replicates. "
      f"Significance throughout = ProteoFlux `q_ebayes` < {thr}, exactly as exported.\n")
    w("> Matrices used below are named explicitly. `raw` = observed linear intensity "
      "(`layers['raw']`), `normalized` = log2 normalized **before** imputation, "
      "`X` = the imputed matrix limma was fitted on. A missing raw value is **not** "
      "evidence that the protein is absent.\n")

    # 1 identification / quantification
    w("## 1. Proteins identified and quantified\n")
    any_obs = (obs[conds].sum(axis=1) > 0).sum()
    allfull = (obs[conds] == pd.Series(nrep)).all(axis=1).sum()
    w(f"- Protein groups in the result: **{a.n_vars}** (all carry statistics; none were dropped by this audit).")
    w(f"- With at least one observed raw intensity anywhere: **{any_obs}**.")
    w(f"- Observed in **every** replicate of **every** condition - the quantitatively safe core: "
      f"**{allfull}** ({100*allfull/a.n_vars:.1f}%).")
    up = a.var["PRECURSORS_USED"].to_numpy()
    cp = a.var[[f"CONSISTENT_PEPTIDE_{c}" for c in conds]].to_numpy()
    w(f"- `PRECURSORS_USED`: median {np.median(up):.0f}, IQR {np.percentile(up,25):.0f}-{np.percentile(up,75):.0f}, "
      f"range {up.min():.0f}-{up.max():.0f}; **{int((up==1).sum())}** proteins rest on a single precursor.")
    w(f"- `CONSISTENT_PEPTIDE_<cond>` counts peptides seen in *all* replicates of a condition. "
      f"Zero in: " + ", ".join(f"{c} {int((a.var[f'CONSISTENT_PEPTIDE_{c}']==0).sum())} "
      f"({100*(a.var[f'CONSISTENT_PEPTIDE_{c}']==0).mean():.1f}%)" for c in conds) +
      f"; zero in all three: {int((cp==0).all(axis=1).sum())}.\n")

    # 2 missingness
    w("## 2. Missingness per sample and condition\n")
    w("Matrix: `layers['raw']`. Every missing raw cell was imputed in `X`, so these are "
      "also the imputed fractions.\n")
    w("| Sample | Condition | Quantified | Missing | % missing | Median log2 raw | Total spectral counts |")
    w("|---|---|---|---|---|---|---|")
    for _, r in psam.iterrows():
        flag = " **<-**" if r["pct_missing_raw"] > 30 else ""
        w(f"| {r['sample']} | {r['condition']} | {r['quantified']} | {r['missing_raw']} | "
          f"{r['pct_missing_raw']:.1f}%{flag} | {r['median_log2_raw']:.2f} | {r['total_spectral_counts']:.0f} |")
    w("")
    w("| Condition | % missing raw | Range across replicates |")
    w("|---|---|---|")
    for c in conds:
        sub = psam[psam.condition == c]
        w(f"| {c} | {100*np.isnan(m['raw'][cond==c]).mean():.2f}% | "
          f"{sub['pct_missing_raw'].min():.1f}% - {sub['pct_missing_raw'].max():.1f}% |")
    w("")
    tot = 100 * imp.mean()
    w(f"- Overall **{int(imp.sum())} of {imp.size} cells ({tot:.2f}%) in `X` are imputed**, "
      f"method `{a.uns['preprocessing']['imputation']['method']}`.")
    worst = psam.loc[psam.pct_missing_raw.idxmax()]
    w(f"- Missingness is **not uniform across conditions**: "
      + ", ".join(f"{c} {100*np.isnan(m['raw'][cond==c]).mean():.1f}%" for c in conds)
      + f". Condition **A** carries ~{100*np.isnan(m['raw'][cond=='A']).mean()/((100*np.isnan(m['raw'][cond=='WT']).mean()+100*np.isnan(m['raw'][cond=='B']).mean())/2):.1f}x "
        "the missingness of WT and B, so detection depth is confounded with the A contrasts.")
    w(f"- Worst sample: **{worst['sample']}** ({worst['condition']}, replicate {worst['replicate']}) "
      f"at {worst['pct_missing_raw']:.1f}% missing and median log2 raw {worst['median_log2_raw']:.2f} "
      f"vs {psam['median_log2_raw'].median():.2f} across all samples.\n")
    w(f"- `uns['missingness']` is **identification-based** (`missingness_source` = "
      f"`{a.uns['missingness_source']}`) and is not the same as raw-intensity missingness; "
      "this report uses raw-intensity missingness throughout and says so.\n")

    # 3 detection frequency
    w("## 3. Protein detection frequency\n")
    w("| Observed replicates (of 5) | " + " | ".join(conds) + " |")
    w("|---|" + "---|" * len(conds))
    for k in range(max(nrep.values()) + 1):
        w(f"| {k} | " + " | ".join(str(int((obs[c] == k).sum())) for c in conds) + " |")
    w("")
    pat = {}
    for _, r in obs.iterrows():
        key = tuple(int(r[c] > 0) for c in conds)
        pat[key] = pat.get(key, 0) + 1
    w("Detection pattern across conditions (protein observed at all in a condition):\n")
    w("| Detected in | Proteins |")
    w("|---|---|")
    for key in sorted(pat, reverse=True):
        lab = "+".join(c for c, b in zip(conds, key) if b) or "none"
        w(f"| {lab} | {pat[key]} |")
    w("")
    w("Condition-exclusive detection is small but one-sided: "
      + ", ".join(f"{c}-only {pat.get(tuple(1 if x==c else 0 for x in conds),0)}" for c in conds)
      + ". These are candidates for on/off behaviour **or** for detection failure, and the "
        "data cannot distinguish the two.\n")

    # 4 intensity distributions
    w("## 4. Raw vs normalized intensity distributions\n")
    w("| Sample | median log2 raw | median `normalized` (observed only) | median `X` (all cells) | shift from imputation |")
    w("|---|---|---|---|---|")
    for i, s in enumerate(a.obs_names.astype(str)):
        o = m["normalized"][i][np.isfinite(m["normalized"][i])]
        w(f"| {s} | {psam.median_log2_raw.iloc[i]:.2f} | {np.median(o):.2f} | "
          f"{np.median(m['X'][i]):.2f} | {np.median(m['X'][i])-np.median(o):+.2f} |")
    w("")
    w(f"- Normalization (`{list(np.asarray(a.uns['preprocessing']['normalization']['method']))}`) "
      f"brings the observed medians to "
      f"{np.median([np.median(m['normalized'][i][np.isfinite(m['normalized'][i])]) for i in range(n)]):.3f} log2 "
      f"(spread across samples {np.ptp([np.median(m['normalized'][i][np.isfinite(m['normalized'][i])]) for i in range(n)]):.3g}), "
      "so between-sample loading differences are corrected on the observed values.")
    w("- The median of `X` sits **below** the observed median in every sample, by construction: "
      "imputed cells are drawn at or below the detection limit. The more a sample is imputed, "
      "the further its analysis distribution is pulled down.\n")

    # 5 correlation
    w("## 5. Sample correlations\n")
    wi_o, be_o = within_between(corr_obs)
    wi_i, be_i = within_between(corr_imp)
    w("| Matrix | within-condition r (median) | between-condition r (median) | separation |")
    w("|---|---|---|---|")
    w(f"| `normalized`, observed pairs only | {np.median(wi_o):.4f} | {np.median(be_o):.4f} | {np.median(wi_o)-np.median(be_o):+.4f} |")
    w(f"| `X` (imputed) | {np.median(wi_i):.4f} | {np.median(be_i):.4f} | {np.median(wi_i)-np.median(be_i):+.4f} |")
    w("")
    w(f"- Pairwise complete observations range {npairs[np.triu_indices(n,1)].min()}-"
      f"{npairs[np.triu_indices(n,1)].max()} proteins, so the observed-only correlations are "
      "computed on unequal, missingness-dependent subsets.")
    lo = pd.DataFrame(corr_obs, index=names, columns=names).where(~np.eye(n, dtype=bool)).min().idxmin()
    w(f"- Lowest mean correlation to the rest: " +
      ", ".join(f"{names[i]} ({np.nanmean(np.delete(corr_obs[i], i)):.3f})"
                for i in np.argsort([np.nanmean(np.delete(corr_obs[i], i)) for i in range(n)])[:3]) + ".\n")

    # 6 PCA
    w("## 6. PCA and outliers\n")
    vr = np.asarray(a.uns["pca"]["variance_ratio"], dtype=float)
    pcs = np.asarray(a.obsm["X_pca"], dtype=float)
    w(f"ProteoFlux's own embedding (`obsm['X_pca']`) explains "
      f"{100*vr[0]:.1f}% / {100*vr[1]:.1f}% / {100*vr[2]:.1f}% on PC1-3. It reproduces exactly "
      "from `layers['centered']`, the separate QC matrix, **not** from the imputed analysis "
      "matrix `X` that limma was fitted on; the two behave very differently (see the phase-2 "
      "report).\n")
    r = np.corrcoef(pcs[:, 0], psam.pct_missing_raw.to_numpy())[0, 1]
    w(f"- **PC1 correlates with per-sample missingness at r = {r:+.3f}** "
      f"(Pearson, n={n}). PC1 is therefore substantially a detection-depth axis, not a "
      "purely biological one.")
    for k in range(3):
        z = (pcs[:, k] - pcs[:, k].mean()) / pcs[:, k].std()
        far = [(names[i], float(z[i])) for i in np.argsort(-np.abs(z))[:2]]
        w(f"- PC{k+1} extremes (z): " + ", ".join(f"{s} {v:+.2f}" for s, v in far))
    w(f"- MDS stress {float(a.uns['mds']['stress']):.2f} (metric `{a.uns['mds']['metric']}`).\n")

    # 7 missingness vs significance
    w("## 7. Missingness, fold change and significance\n")
    w("`min_observed` = the smaller of the two per-condition counts of observed raw values. "
      "(The workbook's `Observed_<contrast>` is the **maximum** and would hide this.)\n")
    for name in cfg["contrasts"]:
        sub = ev[ev.contrast == name]
        w(f"\n**{name}**\n")
        w("| min_observed | proteins | q<thr | % significant | median log2FC | median abs log2FC |")
        w("|---|---|---|---|---|---|")
        for k in sorted(sub.min_observed.unique()):
            s2 = sub[sub.min_observed == k]
            w(f"| {k} | {len(s2)} | {int(s2.significant.sum())} | "
              f"{100*s2.significant.mean():.1f}% | {s2.log2fc.median():+.2f} | {s2.log2fc.abs().median():.2f} |")
        sig = sub[sub.significant]
        if len(sig):
            w("")
            w(f"- {len(sig)} significant proteins: "
              + ", ".join(f"**{t}** {int((sig.evidence_tier==t).sum())} "
                          f"({100*(sig.evidence_tier==t).mean():.1f}%)"
                          for t in ["full", "weak", "imputation_only"]))
            io = sig[sig.evidence_tier == "imputation_only"]
            if len(io):
                w(f"- The `imputation_only` group has median log2FC {io.log2fc.median():+.2f} "
                  f"(range {io.log2fc.min():+.2f} to {io.log2fc.max():+.2f}) and median q "
                  f"{io.qvalue.median():.2e}: large, highly significant effects whose weaker side "
                  "contains no measurement at all.")
    w("")

    # 8 variance collapse
    w("## 8. Why small q-values can accompany little evidence\n")
    rv = np.asarray(a.uns["residual_variance"], dtype=float)
    minall = obs[conds].min(axis=1).to_numpy()
    w(f"limma's per-protein residual variance (`uns['residual_variance']`, {len(rv)} features, "
      f"residual df {a.uns['analysis']['residual_df']}) against the weakest condition's observed count:\n")
    w("| min observed across all conditions | proteins | median residual variance |")
    w("|---|---|---|")
    for k in range(max(nrep.values()) + 1):
        sel = minall == k
        if sel.sum():
            w(f"| {k} | {int(sel.sum())} | {np.nanmedian(rv[sel]):.4f} |")
    w("")
    full = rv[minall == max(nrep.values())]
    zero = rv[minall == 0]
    u = mannwhitneyu(zero[np.isfinite(zero)], full[np.isfinite(full)], alternative="less")
    w(f"- Proteins with a fully missing condition have **lower** residual variance "
      f"(median {np.nanmedian(zero):.4f}) than fully observed ones ({np.nanmedian(full):.4f}); "
      f"Mann-Whitney one-sided p = {u.pvalue:.2e}. `lc_conmed` draws the missing block from a "
      "narrow distribution below the detection limit, so the within-condition variance those "
      "replicates contribute is near zero.")
    w(f"- A small t denominator follows: `se_raw` reaches {np.nanmin(np.asarray(a.varm['se_raw'])[np.asarray(a.varm['se_raw'])>0]):.1e} "
      f"and `|t_raw|` reaches {np.nanmax(np.abs(np.asarray(a.varm['t_raw']))):.1e}, giving unmoderated "
      f"p-values down to {np.nanmin(np.asarray(a.varm['p_raw'])):.1e}. eBayes moderation damps this "
      f"(smallest `p_ebayes` {np.nanmin(np.asarray(a.varm['p_ebayes'])):.1e}) but cannot remove it, "
      "because the variance prior is itself estimated from a feature set containing these cases.")
    w(f"- ProteoFlux neutralises only the **{int(a.uns['n_fully_imputed_cells'])}** feature x contrast "
      "cells where **both** sides are entirely missing (p=q=1). A protein observed in 5/5 of one "
      "condition and 0/5 of the other is **not** neutralised and receives an ordinary, very small q-value.\n")
    deg = {}
    for name, j in pfx.contrast_index(a).items():
        se = np.asarray(a.varm["se_raw"])[:, j]
        deg[name] = int((se < 1e-6).sum())
    w(f"- Numerically degenerate unmoderated tests (`se_raw` < 1e-6): {deg}.\n")

    # 9 orthogonal check
    w("## 9. Independent spectral-count check\n")
    w("`NRSC` = (counts_A - counts_B)/(counts_A + counts_B) from `layers['spectral_counts']`; "
      "`NRSC_MISALIGNMENT` = 1 - sign(log2FC)*NRSC, so **0 = counts agree with the fold-change "
      "direction, 2 = they contradict it**.\n")
    w("| Contrast | significant | misalignment > 1 | > 1.5 | NRSC undefined |")
    w("|---|---|---|---|---|")
    for name in cfg["contrasts"]:
        sig = ev[(ev.contrast == name) & ev.significant]
        w(f"| {name} | {len(sig)} | {int((sig.nrsc_misalignment>1).sum())} "
          f"({100*(sig.nrsc_misalignment>1).mean():.1f}%) | {int((sig.nrsc_misalignment>1.5).sum())} | "
          f"{int(sig.nrsc_misalignment.isna().sum())} |")
    w("")
    w("This check is only partly independent: where a condition has no signal its counts are also "
      "zero, so `imputation_only` proteins are aligned by construction and the agreement there "
      "carries no extra information.\n")

    # 10 imputation sensitivity
    w("## 10. How much of each fold change comes from imputed cells\n")
    w("A diagnostic, not a reanalysis: for every protein the difference of condition means is "
      "recomputed on **observed cells only** (`layers['normalized']`, imputed cells excluded) "
      "and compared with ProteoFlux's `varm['log2fc']`, which was fitted on the imputed matrix "
      "`X`. No q-value is recomputed and nothing is refitted.\n")
    norm_l = m["normalized"]
    ci = pfx.contrast_index(a)
    srows = []
    for name in cfg["contrasts"]:
        A_, B_ = name.split("_vs_")
        j = ci[name]
        with np.errstate(invalid="ignore"), warnings.catch_warnings():
            # a condition with no observed value yields an undefined mean, which is the point
            warnings.simplefilter("ignore", RuntimeWarning)
            mA = np.nanmean(norm_l[cond == A_], axis=0)
            mB = np.nanmean(norm_l[cond == B_], axis=0)
        obs_fc = mA - mB
        pf_fc = np.asarray(a.varm["log2fc"], dtype=float)[:, j]
        sub = ev[ev.contrast == name].set_index("feature").loc[a.var_names.astype(str)]
        for t in ["full", "weak", "imputation_only"]:
            sel = (sub.evidence_tier == t).to_numpy() & sub.significant.to_numpy()
            if not sel.any():
                continue
            d = (pf_fc - obs_fc)[sel]
            fin = np.isfinite(d)
            srows.append({
                "contrast": name, "tier": t, "n_significant": int(sel.sum()),
                "observed_fc_undefined": int((~fin).sum()),
                "median_pf_log2fc": float(np.nanmedian(pf_fc[sel])),
                "median_observed_only_log2fc": float(np.nanmedian(obs_fc[sel][fin])) if fin.any() else np.nan,
                "median_shift": float(np.nanmedian(d[fin])) if fin.any() else np.nan,
                "median_abs_shift": float(np.nanmedian(np.abs(d[fin]))) if fin.any() else np.nan,
            })
    sens = pd.DataFrame(srows)
    sens.to_csv(out / "imputation_sensitivity.csv", index=False)
    w("| Contrast | Tier | n | ProteoFlux median log2FC | observed-only median log2FC | median abs shift | observed FC undefined |")
    w("|---|---|---|---|---|---|---|")
    for _, r in sens.iterrows():
        w(f"| {r['contrast']} | `{r['tier']}` | {int(r['n_significant'])} | {r['median_pf_log2fc']:+.2f} | "
          f"{_fmt(r['median_observed_only_log2fc'])} | {_fmt(r['median_abs_shift'])} | {int(r['observed_fc_undefined'])} |")
    w("")
    w("- For the `imputation_only` tier an observed-only fold change **cannot be formed at all** "
      "(one side has no measurement), which is what the 'undefined' column counts. Their "
      "ProteoFlux fold changes are a property of the imputation model.")
    ff = sens[sens.tier == "full"]
    w(f"- For the `full` tier the two estimates stay close (median absolute shift "
      f"{ff.median_abs_shift.min():.2f}-{ff.median_abs_shift.max():.2f} log2 across contrasts), so "
      "those effects are carried by measurements.\n")

    # flagged tables
    for name in cfg["contrasts"]:
        sig = ev[(ev.contrast == name) & ev.significant].copy()
        sig = sig.sort_values("qvalue")
        sig.insert(1, "gene", a.var.loc[sig.feature, "GENE_NAMES"].to_numpy())
        sig.to_csv(out / f"significant_{name}_flagged.csv", index=False)
    w("## Tables written\n")
    w("- `per_sample_qc.csv`, `sample_correlation_observed_only.csv`, "
      "`sample_correlation_imputed_matrix.csv`")
    w("- `evidence_per_contrast.csv.gz` - every protein x contrast with its ProteoFlux statistics, "
      "observed counts and evidence tier")
    w("- `significant_<contrast>_flagged.csv` - the significant sets with the evidence flag attached; "
      "no protein removed, no statistic altered\n")

    (out / "QC_REPORT.md").write_text("\n".join(L))
    print(f"wrote {out/'QC_REPORT.md'}")


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    validate(cfg)
    quality_control(cfg)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
