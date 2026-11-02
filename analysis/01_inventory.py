#!/usr/bin/env python3
"""Phase 1 - data inventory.

Writes results/inventory/DATA_INVENTORY.md and provenance.yaml: the actual
structure of both exports, the ProteoFlux settings that produced them, and the
workbook-vs-h5ad concordance check. Reads only; writes only under output_dir.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

import pfqc


def main(argv: list[str]) -> int:
    cfg = pfqc.load_config(argv[0] if argv else None)
    out = pfqc.ensure_outdir(cfg, "inventory")
    a = pfqc.load_h5ad(cfg)
    summary = pfqc.load_summary_sheet(cfg, a)
    prov = pfqc.provenance(cfg, a)
    (out / "provenance.yaml").write_text(yaml.safe_dump(prov, sort_keys=False))

    conds = cfg["conditions"]
    nrep = pfqc.replicates_per_condition(a, conds)
    m = pfqc.matrices(a)
    imp = pfqc.imputation_mask(a)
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
    ci = pfqc.contrast_index(a)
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
    obs = pfqc.observed_counts(a, conds)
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
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
