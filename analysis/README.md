# ProteoFlux downstream QC audit - NS001 (brusatol), WT / A / B

An audit of existing ProteoFlux v1.10.4 results. It establishes what can be trusted in
them. It is **not** a reanalysis: no statistic is recomputed, no protein is excluded, and
the input files are never written to.

## What this does and deliberately does not do

Does:
- documents the real structure of both exports and the settings that produced them;
- checks the workbook against the h5ad and the matrices against each other;
- separates **observed** values, **imputed** values and **inferred** statistics;
- annotates every protein x contrast with how much measurement sits behind it;
- produces exploratory figures that each name the matrix they were drawn from.

Does not:
- recompute q-values, refit limma, or apply BH to a filtered subset (the exported
  q-values were corrected over all 3582 features; a subset of them is not a valid FDR);
- drop proteins or samples;
- interpret biology or run pathway analysis.

## Layout

```
analysis/                 this workflow (inputs stay in the parent directory)
  config.yaml             paths, conditions, contrasts, thresholds, palette
  pfqc.py                 loading, alignment, evidence, PCA/missingness diagnostics
  pfstyle.py              the shared publication figure style
  01_inventory.py          -> results/inventory/
  02_qc_audit.py           -> results/qc/
  03_figures.py            -> results/figures/              (fig01-07)
  04_pca_diagnostics.py    -> results/pca_missingness/
  05_figures_diagnostics.py-> results/pca_missingness/figures/ (fig08-13)
  06_normalisation.py      -> results/proda/{input,normalisation}/
  proda_fit.R              one proDA fit, all three contrasts (R/Bioconductor)
  07_proda_run.py          drives proda_fit.R: 4 analyses + optional 15 LOO refits
  08_integrate.py          -> results/proda/ integrated table, comparisons, report
  09_figures_proda.py      -> results/proda/figures/           (fig14-17)
  10_figures_publication.py-> results/figures_publication/     (figR1-R4)
  test_integrity.py       sample alignment and data integrity (23 tests)
  test_diagnostics.py     phase-2 PCA and missingness calculations (16 tests)
  test_proda.py           phase-3 matrices, normalisation and proDA (17 tests)
  test_figures_publication.py  plotting invariants for figR1-R4 (19 tests)
  validate_palette.py     colourblind-safety checks for the figure palette
  reports/                the two hand-authored assessments (source of truth;
                          run.sh copies them into results/)
  environment.yml         conda/mamba environment (Python)
  environment-r.yml       conda/mamba environment (R + Bioconductor proDA)
  run.sh                  local run (both phases)
  submit_hpc.sbatch       Slurm run
results/                  ALL generated output - safe to delete; ./run.sh rebuilds it
  ASSESSMENT.md           phase 1 - is the dataset trustworthy  (copied from reports/)
  inventory/              DATA_INVENTORY.md, provenance.yaml
  qc/                     QC_REPORT.md + the CSVs behind it
  figures/                fig01-07 as PDF/SVG/600-dpi PNG + FIGURES.md
  pca_missingness/        phase 2 - what drives the WT/A/B separation
    CRITICAL_ASSESSMENT.md    conclusions and next analysis  (copied from reports/)
    PCA_MISSINGNESS_REPORT.md the quantitative comparison
    *.csv                     every table behind it
    figures/                  fig08-13 + FIGURES.md
  figures_publication/    figR1-R4, the revised publication figures
    FIGURE_REVISION.md        before/after assessment + QC   (copied from reports/)
    CAPTIONS.md               captions and the colour contract
  proda/                  phase 3 - missing-aware reanalysis
    PRODA_ASSESSMENT.md       the scientific conclusions     (copied from reports/)
    PRODA_REPORT.md           counts, comparisons, power, labels
    integrated_results.csv.gz the single protein-level table (main deliverable)
    method_comparison.csv, complete_case_benchmark.csv, detectable_effect_size.csv
    leave_one_out_influence.csv, fit_info.csv
    input/                    matrices and metadata handed to R
    fits/, loo/               raw proDA output per analysis
    normalisation/            offsets, fold-change comparison, NORMALISATION.md
    figures/                  fig14-17 + FIGURES.md
```

## Phases

**Phase 3** (`06`-`09`) re-estimates the differential abundance with Bioconductor proDA,
which models left-censored dropout instead of imputing it. Four analyses cross two
normalisations (ProteoFlux's own, and offsets estimated on the 2117 proteins observed in
every run) with sample 008 in and out, plus a 15-fit leave-one-out influence pass. The
008 exclusions are sensitivity analyses; 008 is removed from no input.

**Phase 1** (`01`-`03`) asks whether the ProteoFlux output is internally consistent and
what evidence sits behind each statistic. **Phase 2** (`04`-`05`) asks what the
separation between WT, A and B actually is: it compares PCA on the QC matrix, the
imputed analysis matrix, complete-case data and a fixed high-coverage subset under four
missing-value treatments, holds out sample 008 as a labelled sensitivity, and tests
whether missingness is intensity-dependent and whether normalisation is biased by it.

Separation is quantified with silhouette on PC1-2 and PERMANOVA pseudo-F with 9999
permutations (seed 0), because n = 15 does not support a parametric test.

Neither phase recomputes a ProteoFlux statistic, excludes a protein from any table, or
removes a sample from any input. Sample 008 is held out only in rows and panels that
say so.

## Running it

```bash
mamba env create -f environment.yml   -n proteoflux-qc    # Python
mamba env create -f environment-r.yml -n proteoflux-r     # R + proDA
conda activate proteoflux-qc
export PROTEOFLUX_R=$CONDA_PREFIX/../proteoflux-r         # or any env prefix
PRODA_LOO=1 ./run.sh          # tests, then all three phases (LOO adds ~13 min)

# HPC (Slurm)
PROTEOFLUX_QC_ENV=/path/to/envs/proteoflux-qc sbatch submit_hpc.sbatch
```

Point the scripts at other data by editing `config.yaml`, or pass a different one:
`./run.sh my_config.yaml`. Paths in it may be absolute or relative to the config file.
Every script writes only under `output_dir`.

`results/inventory/provenance.yaml` records the interpreter, package versions, input
file sizes, the thresholds used, and the ProteoFlux settings read out of the h5ad.

## Field semantics that matter

Taken from the ProteoFlux docs (`docs/RESULTS.md`) and verified against this file.

| Thing | What it actually is |
|---|---|
| `X` | normalized log2 **after imputation** - the matrix limma was fitted on |
| `layers['normalized']` | after normalization, **before** imputation |
| `layers['raw']` | filtered/censored, rolled-up, **linear** intensity |
| `layers['qvalue']`, `['pep']` | **identification** confidence from the search engine, *not* differential significance |
| `varm['q_raw']`, `['se_raw']` | **unmoderated** statistics - `raw` here does not mean raw intensity |
| `varm['q_ebayes']` | the moderated q-value, and what the workbook exports as `QVALUE_<contrast>` |
| `uns['missingness']` | counts gaps in the **identification** layer, not in raw intensity |
| `Observed_<contrast>` | the **maximum** of the two condition counts, so it hides the weaker side |

Three traps this workflow guards against, each covered by a test:

1. **The workbook and the h5ad are in different row orders.** Join on `UNIPROT_AC`;
   positional alignment mismatches every protein.
2. **Imputation has no exported mask.** A cell is an analysis fill where `normalized`
   is NaN and `X` is finite - that is the documented way to recover it.
3. **Neutralisation only fires when *both* sides are empty.** A protein seen in 5/5 of
   one condition and 0/5 of the other is not neutralised and gets an ordinary, very
   small q-value.

## Evidence tiers

`min_observed` is the smaller of the two per-condition counts of non-missing raw
intensities in a contrast - the weaker side.

| Tier | Rule | Reading |
|---|---|---|
| `full` | min_observed >= 3 of 5 | both sides measured in most replicates |
| `weak` | 1-2 of 5 | the weaker side is mostly imputed |
| `imputation_only` | 0 of 5 | one side has no measurement at all |

Tiers annotate. They never change a statistic and never remove a protein from a table;
the flagged CSVs in `results/qc/` carry every significant protein with its tier attached.

## Figures

Drawn to the project figure specification:

- 180 mm double-column width; left and bottom spines only at 0.75 pt black; no
  gridlines and no background fill; outward ticks (major 2.5 pt / 0.75 pt, minor
  1.5 pt / 0.6 pt).
- Arial with Helvetica and Liberation Sans fallbacks (this cluster resolves to
  Liberation Sans, the metric-compatible Arial substitute). 7 pt ticks, 8 pt axis
  labels, 8 pt bold panel letters placed outside the axes.
- Axis labels carry units in square brackets; bar y-axes start at zero with
  round-number ticks.
- PDF, SVG and 600-dpi PNG, with `pdf.fonttype` 42 so text stays editable in
  Illustrator.
- Bar panels show capped error bars (0.75 pt, capsize 1.5) with the individual runs
  overlaid as jittered open circles and n stated on the panel.
- fig01A is the signature twin-axis panel: the control variable (median observed raw
  intensity) sits on a secondary right axis in `#B3B3B3`, with its spine, ticks and
  label in the same grey so it reads as subordinate.
- Series are direct-labelled next to the data, with leader lines where clouds overlap.
  No figure uses a legend box.

**Colour is hierarchy, not variety.** In the publication figures (`figR1`-`figR4`) hue
means **condition and nothing else**; observation coverage, being an ordered variable,
uses a single-hue lightness ramp with a shape backup:

| Channel | Meaning | Values |
|---|---|---|
| hue | condition | WT black, A blue `#0072B2`, B amber `#E69F00` |
| lightness + shape | coverage | both >=3/5 black circle, weaker 1-2/5 grey triangle, one 0/5 light square |

The historical figures (`fig01`-`fig17`) predate this and reuse the condition hues for
coverage; `config.yaml` keeps those keys marked deprecated so they still render
identically. See `reports/FIGURE_REVISION.md`.

`#D9D9D9` is the non-significant class, `#B3B3B3` is used only for the subordinate
control axis, and `#B02418` red is reserved for annotation - threshold lines, guide
lines and callouts - and is never a data series.

Validated, not eyeballed:

```bash
python validate_palette.py "#000000,#0072B2,#E69F00" --figure-spec
```

checks the greyscale relative-luminance gap (worst 0.152, needs > 0.08) and
deuteranopia separation under Machado et al. 2009 (worst dE 37.3). Adding the
non-significant grey keeps both at 0.152 and 19.8. `validate_palette.py` is a Python
port of the dataviz validator, written because `node` is not available on this
cluster; it also retains the original lightness/chroma/contrast checks under its
default mode, which a black-led palette is expected to fail by design.

Condition and evidence tier are additionally encoded by marker shape, so no class
depends on hue alone.

Each figure's caption in `results/figures/FIGURES.md` states the matrix it uses.
Imputed cells are drawn separately wherever a panel can separate them, and where a
panel cannot the caption says so.

## Tests

```bash
python -m pytest test_integrity.py test_diagnostics.py test_proda.py \
                 test_figures_publication.py -q                          # 75 tests
```

`test_integrity.py` (23) covers the balanced design, replicate uniqueness, per-sample
intensity alignment between the two exports, identical ID sets, workbook-vs-h5ad
statistic agreement, `Observed_*` semantics, imputation-mask consistency (every missing
raw value filled, no observed value altered), the identification-q-value filter, `varm`
shapes and contrast order, non-pilot status, and the neutralisation rule.

`test_diagnostics.py` (16) covers the phase-2 calculations: that `obsm['X_pca']`
reproduces from `layers['centered']` and *not* from `X`, that the complete-case and
coverage subsets mean what they say, that holding a sample out can only grow the
complete-case set, PERMANOVA behaviour on planted and null separations and its
reproducibility under a fixed seed, that `pca_summary` refuses a matrix with gaps and
keeps sample rows aligned when one is held out, that re-normalisation equalises medians
on the shared set while preserving every within-sample difference, and that the
detection-versus-abundance curve is bounded and monotone.

`test_proda.py` (17) covers phase 3: that `lognorm` is log2 of `raw`, that the ProteoFlux
normalisation is a per-sample constant, that the shared reference set is derived without
imputed values, that Strategy B equalises medians while preserving NA and every
within-sample difference, that the two normalisations differ by an exact constant for
complete proteins, that the matrices handed to R are proteins x samples with the right
sample and protein order and leak no imputed value, that every fit covers all proteins
and contrasts, that contrast signs match observed condition means, that the 14-sample
fits dropped only 008 and kept the protein universe fixed, that the integrated table
joins by identifier, that the labels are exclusive, and that proDA agrees with an
ordinary t-test where nothing is missing.

### A correction this phase produced

The phase-1 figures described `obsm['X_pca']` as computed on the imputed matrix `X`. It
is not: it reproduces exactly from `layers['centered']`, ProteoFlux's separate QC
matrix. The phase-1 outputs have been corrected and a regression test pins it. This
matters because the two matrices separate the conditions very differently.
