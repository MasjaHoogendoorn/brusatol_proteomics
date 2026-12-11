# NS001 · Brusatol proteomics: WT, A and B

Differential protein abundance between three conditions, WT, A and B, with five LC-MS/MS runs each. [define WT, A and B] The raw data were processed by the Biozentrum Proteomics Core Facility with ProteoFlux 1.10.4; this repository re-analyses their protein quantities.

**Start here:** `NS001_brusatol.ipynb`, in four parts: understanding the measurements (Figure 1); evaluating normalisation (Figures 2–3); establishing the differential abundance findings (Figure 4, Supplementary Figure 1, Table 1); interpreting the biology (Figures 5–6, Table 2), followed by limitations and conclusions.

**Why the analysis was done this way:** `output/methodological_evaluation/Analytical_choices.docx` and `analysis_comparison.html` (six analyses side by side; opens offline in a browser).

## Primary analysis

1. **Normalisation**: median normalisation on a common reference. Each run is shifted so that the median log₂ intensity of the 2,117 proteins measured in all 15 runs is the same in every run; the shift is applied to all 3,582 proteins. (The all-protein median, the Biozentrum's setting, depends on each run's coverage; see Figures 2 and 3.)
2. **Test**: one proDA model of WT, A and B together; missing values are not imputed. Benjamini–Hochberg adjustment within each comparison over all proteins (*q*).
3. **Significant**: q < 0.05 and |log₂ fold change| ≥ 1.
4. **Reporting criteria**, applied after the test; they decide which significant proteins are reported but change no fold change or q-value:
   - quantified in at least 3 of 5 runs of both compared conditions;
   - not a biological exclusion (the PI's list of protein families whose abundance can vary with parasite stage or clone: `input/Potential Genes To Remove Based on Biology.xlsx`).

A *finding* is a significant protein that meets both criteria. **Sensitivity analysis**: the same test with a separate proDA model for each comparison (pairwise), on the same normalised data. All settings are in `src/ns001/config.py`.

## Figures and tables

| | Question | Data and model | Content |
|---|---|---|---|
| **Figure 1** | How complete and consistent are the measurements? | input intensities; no model | proteins quantified per run; coverage by abundance decile; run-to-run consistency |
| **Figure 2** | How does normalisation change the sample profiles? | input and both normalisations; no model | reference-protein intensities (a–c) and PCA (d–f) before and after each normalisation |
| **Figure 3** | How does normalisation change the protein fold changes? | both normalisations; three-condition proDA | MA plots of the three comparisons with their running medians overlaid |
| **Figure 4** | How sensitive are the findings to the statistical design? | common reference; three-condition and pairwise proDA | volcano plots after the reporting criteria, primary above, sensitivity below; the two A vs B acyl-CoA synthetases labelled. Interactive version of the primary row (filters, search, hover): `output/figures/volcano_interactive.html` |
| **Supplementary Figure 1** | What do the reporting criteria remove? | as Figure 4 | the volcano plots with all proteins (`output/supplementary/`) |
| **Table 1** | | common reference; three-condition proDA | every significant protein, with coverage and exclusion status |
| **Figure 5** | What abundance patterns do the findings show? | common reference; three-condition proDA | the 8 finding proteins: a measured abundance (row z-scores) in all 15 runs, missing values marked; b model-estimated log2 fold changes in all three comparisons, findings marked |
| **Figure 6** | What evidence supports the two A vs B acyl-CoA synthetase candidates? | common reference; three-condition proDA statistics | intensities and peptides per run for PF3D7_0401900 and PF3D7_1479000 |
| **Table 2** | | common reference; three-condition proDA | three acyl-CoA synthetases (PF3D7_0401900, PF3D7_1479000, PF3D7_0215000) in all comparisons |

Figures follow the Nature figure guide (89–183 mm wide, 5.5–8 pt Arial-compatible text, bold lower-case panel letters) and are saved as PDF, SVG, EPS and 600 dpi PNG; the rules are in `src/ns001/style.py`.

## Contents

```
NS001_brusatol.ipynb        the analysis, with its outputs
input/                      data received, read-only (not in git)
  20261014-145614_NS001_proteoflux_results.h5ad    ProteoFlux result: protein quantities, Biozentrum statistics
  20261014-145614_NS001_proteoflux_table.xlsx      the same result as a spreadsheet (not read by the code)
  Potential Genes To Remove Based on Biology.xlsx  the PI's biological exclusion list
src/ns001/                  code used by the notebook and the scripts
  config.py                 file locations and settings
  inputs.py                 reads input/
  normalisation.py          the two median normalisations
  proda.py, R/proda.R       the proDA fits
  data.py                   loads input/ and output/statistics/
  results.py                reporting criteria and result tables
  checks.py                 asserts every number quoted in the notebook
  figures.py, style.py      Figures 1–6, Supplementary Figure 1 and their shared style
  interactive.py            the interactive volcano page
  comparison.py, evaluation.py, templates/    the methodological evaluation
scripts/
  fit_models.py             normalise and fit proDA       -> output/statistics/ (about 5 min)
  fit_limma_with_imputation.py   re-run the Biozentrum's limma analysis -> output/statistics/
  make_figures_and_tables.py     figures and tables without the notebook
  run_notebook.py           run the notebook from top to bottom and save it
  check_html.py, check_html.js   check the two interactive pages against the statistics (needs Node.js)
  build_analysis_comparison.py   -> output/methodological_evaluation/analysis_comparison.html
  build_analytical_choices.py    -> output/methodological_evaluation/Analytical_choices.docx
envs/                       conda environments (Python; R with proDA; limma re-analysis)
output/                     everything generated (not in git)
  statistics/               normalised data and model fits (inputs to everything else)
  figures/                  Figures 1–6; volcano_interactive.html
  supplementary/            Supplementary Figure 1
  tables/                   result tables (below)
  methodological_evaluation/   analysis_comparison.html, Analytical_choices.docx
```

## Tables (`output/tables/`)

| File | Contents |
|---|---|
| `differential_abundance.csv` | every protein in every comparison: runs measured per condition, log2 fold change, SE, p, q, and the reporting criteria (Table S[...]) |
| `significant_proteins.csv` | the significant rows of the table above |
| `summary.csv` | counts per comparison |
| `acyl_coa_synthetases.csv` | the 11 acyl-CoA synthetases in the data |
| `runs.csv` | proteins measured, normalisation shift and the PCA scores of Figure 2d–f (`pc1_`/`pc2_` before normalisation and after each normalisation) per run |

Columns: `protein_group` is the UniProt protein group, `gene_id` the PlasmoDB gene ID(s), `runs_WT/A/B` the runs (of 5) in which the protein was measured, `log2fc` log2(first / second condition), `qvalue` the Benjamini–Hochberg-adjusted p-value.

## Reproducing

```bash
mamba env create -f envs/environment.yml      # Python (proteoflux-qc)
mamba env create -f envs/environment-r.yml    # R with proDA (proteoflux-r)
conda activate proteoflux-qc

python scripts/fit_models.py                  # only to refit; output/statistics/ already holds the fits
python scripts/run_notebook.py                # notebook, figures and tables (or make_figures_and_tables.py)
python scripts/build_analysis_comparison.py
python scripts/build_analytical_choices.py    # needs pandoc (on PATH or NS001_PANDOC)
python scripts/check_html.py                  # optional; needs Node.js
```

Nothing after `fit_models.py` fits a model: everything else reads `input/` and `output/statistics/`, and the notebook's first cell (`checks.verify`) stops if a number quoted in its text no longer matches.

**Regenerable and frozen results.** The proDA fits, both normalisations and the pairwise fits are regenerated by `fit_models.py`, which reproduces the stored files exactly (checked 2026-12-11). The two `limma_with_imputation_*.csv.gz` files are frozen: they were made with ProteoFlux's own code by an earlier version of this repository and have not been re-created by the current `fit_limma_with_imputation.py`, which needs the ProteoFlux 1.10.4 source on `PYTHONPATH` and `envs/environment-limma.yml`. They are used only in the methodological evaluation (analyses A and B).
