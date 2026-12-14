# NS001 brusatol proteomics

Label-free proteomics of *Plasmodium falciparum* parasites of three conditions, WT, A and B
[define WT, A and B], analysed by Masja Hoogendoorn at Swiss TPH. The analysis starts from the
protein quantities produced by the Biozentrum Proteomics Core Facility (ProteoFlux 1.10.4).

A significant difference shows that a protein's abundance differs between conditions, not why.
Whether the five runs of a condition are independent cultures or repeated measurements of one
preparation is not recorded.

## The experiment

| | NS001 |
|---|---|
| conditions | WT, A and B |
| runs per condition | 5 (WT 001–005, A 006–010, B 011–015) |
| proteins quantified | 3,582 |
| normalisation | median of the 2,117 proteins quantified in all 15 runs |
| primary analysis | one proDA model of WT, A and B, without imputation |
| sensitivity analysis | a separate proDA model for each pair of conditions |
| significant | q < 0.05 and at least twofold |
| reported as a finding | significant, quantified in ≥3 of 5 runs of both conditions, not on the PI's exclusion list |

The reporting criteria select which significant proteins are reported. They change no fold
change or q-value.

## Where to start

| To | open |
|---|---|
| read the analysis | the notebook `NS001_brusatol.ipynb` |
| explore Figure 4 (both proDA designs) | `output/figures/volcano_interactive.html` |
| find exact numbers | `output/tables/differential_abundance.csv` (Table S[...]) |
| compare a protein across six analyses (supplementary) | `output/supplementary/analysis_comparison.html` |

The notebook in the repository is stored without its figures and tables. Run it locally, or
open the copy shared with `output/`, to see them.

## Software

```bash
mamba env create -f envs/environment.yml      # Python, environment proteoflux-qc
mamba env create -f envs/environment-r.yml    # R with proDA, environment proteoflux-r
conda activate proteoflux-qc
```

## Input data

```
input/20261014-145614_NS001_proteoflux_results.h5ad    protein quantities and the Biozentrum's statistics
input/20261014-145614_NS001_proteoflux_table.xlsx      the same as a spreadsheet (not read by the code)
input/Potential Genes To Remove Based on Biology.xlsx  the PI's biological exclusion list
```

`input/` and `output/` are not in the repository and are shared separately. The code never
modifies `input/`.

## Running the analysis

Open the notebook in Jupyter and run all cells from top to bottom, or run it from the command
line:

```bash
jupyter lab NS001_brusatol.ipynb
python scripts/run_notebook.py                # the same, without opening Jupyter
python scripts/build_analysis_comparison.py   # output/supplementary/analysis_comparison.html
```

Every setting (file paths, thresholds, conditions, normalisation) is in `src/ns001/config.py`,
which the notebook and the scripts share; the notebook's section 01 shows them.

The model fits are already stored in `output/statistics/`. `python scripts/fit_models.py`
refits them (about 5 min) and reproduces the stored files exactly. The two
`limma_with_imputation_*.csv.gz` files there are frozen: they come from an earlier version of
this repository and are used only to compare with the Biozentrum's analysis.

The notebook's setup section stops if a number quoted in its text no longer matches the data.
`python scripts/check_html.py` (needs Node.js) checks the two interactive pages in the same way.

## Where the results go

```
output/figures/                Figures 1–5 as PDF, SVG, EPS and 600 dpi PNG; volcano_interactive.html
output/supplementary/          Supplementary Figure 1; analysis_comparison.html
output/tables/                 differential_abundance, significant_proteins, summary, acyl_coa_synthetases, runs
output/statistics/             normalised data and model fits
```

In the tables, `log2fc` is log₂(first / second condition) and `qvalue` the
Benjamini–Hochberg-adjusted p-value. A finding is a row with `result` = `significant, well
quantified` and an empty `biological_exclusion`.

## What the code does

```
src/ns001/config.py           file locations and every setting
src/ns001/inputs.py, data.py  read input/ and the stored fits in output/statistics/
src/ns001/normalisation.py    the two median normalisations
src/ns001/proda.py, R/proda.R the proDA models
src/ns001/results.py          reporting criteria and result tables
src/ns001/figures.py          every figure; style.py holds the figure style
src/ns001/checks.py           checks every number quoted in the notebook
src/ns001/interactive.py      the interactive volcano page
src/ns001/comparison.py       the analysis comparison page
src/ns001/templates/          HTML templates of the two interactive pages

scripts/run_notebook.py                 run the notebook and save it
scripts/make_figures_and_tables.py      figures and tables without the notebook
scripts/build_analysis_comparison.py    the analysis comparison page
scripts/fit_models.py                   normalise and refit proDA
scripts/fit_limma_with_imputation.py    re-run the Biozentrum's limma analysis (frozen files)
scripts/check_html.py                   check both interactive pages against the statistics
```
