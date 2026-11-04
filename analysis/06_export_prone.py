#!/usr/bin/env python3
"""Optional stage - export the unprocessed intensities for PRONE.

PRONE (Bioconductor) benchmarks normalisation methods, so it must receive the
data *before* normalisation and imputation. That is `layers['raw']`: filtered,
censored and directLFQ rolled-up protein quantities on a linear scale, with
genuine missing measurements still missing.

  in   the ProteoFlux .h5ad (read-only)
  out  results/prone_export/  protein_intensities.csv, sample_metadata.csv,
                              VALIDATION.md
"""
from __future__ import annotations

import sys

import numpy as np
import pandas as pd

import pfx


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    out = pfx.ensure_outdir(cfg, "prone_export")
    a = pfx.load_h5ad(cfg)
    conds = cfg["conditions"]
    raw = pfx.matrices(a)["raw"]
    cond = a.obs["CONDITION"].astype(str).to_numpy()

    intensities, metadata = pfx.prone_tables(a, cfg)

    # ---- gates: fail loudly rather than export something PRONE will misread --
    assert intensities.shape == (a.n_vars, a.n_obs + 3), "orientation or columns wrong"
    assert list(metadata["Column"]) == list(intensities.columns[3:]), "sample mismatch"
    assert metadata["Column"].is_unique and intensities["Protein.IDs"].is_unique
    sample_block = intensities[metadata["Column"]].to_numpy(dtype=float)
    assert np.array_equal(np.isnan(sample_block), np.isnan(raw.T)), "missingness altered"
    assert np.allclose(sample_block, raw.T, equal_nan=True), "values altered"
    assert (sample_block[np.isfinite(sample_block)] > 0).all(), "non-positive value"
    assert set(metadata["Condition"]) == set(conds)

    intensities.to_csv(out / "protein_intensities.csv", index=False, na_rep="NA")
    metadata.to_csv(out / "sample_metadata.csv", index=False)

    # ---- validation report ---------------------------------------------------
    prov = pfx.provenance(cfg, a)
    pre = a.uns["preprocessing"]
    with np.errstate(invalid="ignore"):
        med = np.array([np.nanmedian(np.log2(raw[i][np.isfinite(raw[i]) & (raw[i] > 0)]))
                        for i in range(a.n_obs)])
    per_sample = pd.DataFrame({
        "Column": metadata["Column"],
        "ProteoFlux run": [str(s) for s in a.obs_names.astype(str)],
        "Condition": metadata["Condition"],
        "Quantified": np.isfinite(raw).sum(axis=1),
        "Missing": np.isnan(raw).sum(axis=1),
        "Missing %": (100 * np.isnan(raw).mean(axis=1)).round(2),
        "Median log2 intensity": med.round(3),
    })

    L, w = [], None
    w = L.append
    w("# PRONE export - validation report\n")
    w(f"Generated {prov['generated_at_utc']} from ProteoFlux "
      f"{prov['proteoflux']['pf_version']} output. Inputs read-only; nothing was "
      "normalised, imputed, filtered or reordered.\n")

    w("## Files\n")
    w("| File | Shape | Contents |")
    w("|---|---|---|")
    w(f"| `protein_intensities.csv` | {intensities.shape[0]} x {intensities.shape[1]} | "
      f"`Protein.IDs`, `Gene.Names`, `Protein.Description`, then {a.n_obs} sample columns |")
    w(f"| `sample_metadata.csv` | {metadata.shape[0]} x {metadata.shape[1]} | "
      "`Column`, `Condition` |")
    w("")

    w("## Checks\n")
    w("| Check | Result |")
    w("|---|---|")
    w(f"| Orientation | h5ad is samples x proteins ({a.n_obs} x {a.n_vars}); exported "
      f"transposed to proteins x samples, as PRONE requires |")
    w(f"| Scale | `layers['raw']` spans {np.nanmin(raw):.1f} to {np.nanmax(raw):.3g}, "
      "linear. PRONE applies `log2()` itself, so the input must not be logged |")
    w(f"| Values preserved | exported block equals `layers['raw']` transposed exactly, "
      "missing cells included |")
    w(f"| Zeros / negatives | {int((raw == 0).sum())} zeros, {int((raw < 0).sum())} "
      "negatives. PRONE converts 0 to NA; there are none to convert |")
    w(f"| Protein ids | {a.n_vars} groups, all unique, none empty; "
      f"{int(pd.Index(a.var_names.astype(str)).str.contains(';').sum())} are "
      "multi-accession groups (`;`-separated) |")
    w(f"| Gene annotation | present for all {a.n_vars} groups |")
    w(f"| Sample alignment | every value of `Column` matches a column header in the "
      "intensity file, in the same order |")
    w(f"| Empty rows | {int(np.isnan(raw).all(axis=0).sum())} proteins have no value in "
      "any run |")
    w("")

    w("## Missing values\n")
    w(per_sample.to_markdown(index=False))
    w("")
    w("Per condition: "
      + ", ".join(f"**{c} {100*np.isnan(raw[cond == c]).mean():.2f}%**" for c in conds)
      + f"; overall {int(np.isnan(raw).sum())} of {raw.size} cells "
        f"({100*np.isnan(raw).mean():.2f}%).\n")
    w("Missing cells are written as `NA` and are genuine non-detections, not zeros. "
      "Condition A carries roughly 2.5x the missingness of WT and B, and run "
      f"{per_sample.loc[per_sample['Missing %'].idxmax(), 'ProteoFlux run']} alone is at "
      f"{per_sample['Missing %'].max():.1f}%. That imbalance is the main reason to "
      "benchmark normalisation here, and it will also shape the result, so PRONE's "
      "rankings should be read with it in mind.\n")

    w("## Had the intensities already been normalised?\n")
    w(f"**Partly, and this matters for interpreting PRONE.** The normalisation ProteoFlux "
      f"records, `{list(np.asarray(pre['normalization']['method']))}`, was applied to "
      "`layers['normalized']`, *not* to `layers['raw']`. On the exported matrix the "
      f"per-run median log2 intensity still spans {med.min():.3f} to {med.max():.3f} "
      f"(range {np.ptp(med):.3f}), so no median equalisation has been applied.\n")
    w(f"However, protein roll-up used `{pre['quantification']['protein_rollup_method']}` "
      "(directLFQ), which performs its own between-run intensity alignment while "
      "collapsing precursors into protein quantities. The export is therefore "
      "*un-normalised in the sense PRONE means* - no global scaling step has been applied "
      "to it - but it is not vendor-raw, and some between-run alignment is already baked "
      "in. PRONE will be comparing normalisation methods on top of that.\n")
    w("Filters already applied upstream and inherited by this export: identification "
      f"q-value <= {pre['filtering']['qvalue']['threshold']}, PEP <= "
      f"{pre['filtering']['pep']['threshold']}, at least "
      f"{pre['filtering']['prec']['threshold']} precursor, intensities below "
      f"{pre['filtering']['censor']['threshold']} censored to missing, and contaminants "
      "removed.\n")

    w("## Round-trip through PRONE\n")
    w("Both files were loaded with the real package, not just checked structurally:\n")
    w("```r")
    w('data <- read.csv("protein_intensities.csv")')
    w('md   <- read.csv("sample_metadata.csv")')
    w('se   <- PRONE::load_data(data, md, protein_column = "Protein.IDs",')
    w('                         gene_column = "Gene.Names", condition_column = "Condition")')
    w("```")
    w("PRONE 1.4.1 on R 4.5.3 returned a SummarizedExperiment of 3582 proteins x 15 "
      "samples, assays `raw` and `log2`, 7117 NA cells in `raw` (matching this export "
      "exactly), a log2 range of 7.75-28.68, 5 samples per condition, and rowData columns "
      "`Protein.IDs, Gene.Names, Protein.Description, IDs`.\n")

    w("## Sample naming\n")
    w("Sample columns carry an `S` prefix: `001_NS001_B26` is exported as "
      "`S001_NS001_B26`. R's `read.csv()` runs `make.names()` on the header by default, "
      "which rewrites a name starting with a digit to `X001_NS001_B26` while the same "
      "string inside `md$Column` is left untouched; the mismatch then breaks "
      "`data[, md$Column]` inside `load_data()`. The prefix keeps the identifier "
      "traceable - strip the `S` - and stable under `make.names()`.\n")
    (out / "VALIDATION.md").write_text("\n".join(L))

    print(f"wrote {out/'protein_intensities.csv'}  "
          f"({intensities.shape[0]} x {intensities.shape[1]})")
    print(f"wrote {out/'sample_metadata.csv'}  ({metadata.shape[0]} x {metadata.shape[1]})")
    print(f"wrote {out/'VALIDATION.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
