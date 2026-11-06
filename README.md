# Proteomics — NS001 brusatol (*Plasmodium falciparum*)

Downstream analysis of one ProteoFlux v1.10.4 run: 15 MS runs (WT, A, B; 5 replicates
each), 3582 protein groups.

The two ProteoFlux exports are the only inputs. Everything else in `results/` is
generated and can be deleted; `./analysis/run.sh` rebuilds it.

---

## What the workflow does

```
inputs ─► 1 validate + QC ─► 2 preprocessing ─► 3 differential ─► 4 filtering ─► 5 figures
```

| Stage | Script | Question | Output |
|---|---|---|---|
| 1 | `01_validate_qc.py` | Do the two exports agree, what settings produced them, and what evidence sits behind each statistic? | `results/validation`, `results/qc` |
| 2 | `02_preprocessing.py` | How much do effects depend on the normalisation reference, and how much of the WT/A/B separation is a property of missingness? | `results/preprocessing`, `results/differential/input` |
| 3 | `03_differential.py` + `proda_fit.R` | Which differences survive a model that treats missing values as unknown? | `results/differential` |
| 4 | `04_filtering.py` | Does restricting the protein set change the normalisation, and is missingness explained by abundance? Its **global** >=3/5-in-every-condition coverage rule is superseded by stage 4b for the differential result; the normalisation and missingness evidence remains current. | `results/filtering` |
| 4b | `04b_contrast_filtering.py` + `pf_refit.py` | **The current filtering stage.** Per-contrast coverage (>=3/5 in both compared conditions): what is rescued, which published results survive descriptively, and what survives refitting with ProteoFlux's own code. | `results/filtering/{contrast,refit}` |
| 7 | `07_two_by_two.py` + `07b_two_by_two_compare.py` | Normalisation reference x inference method, as a controlled 2x2 on one fixed protein set: all·impute (**A**, the delivered analysis), cc·impute (**B**), all·proDA (**C**), cc·proDA (**D**). All four use the same 3582 protein groups, the same 15 runs and one three-condition design; coverage and the PI exclusions annotate the output and filter nothing. | `results/two_by_two` |
| 5 | `05_figures.py` | — | `results/figures/{main,supplementary,filtering,two_by_two}` |
| 11 | `11_presentation_overlap.py` | Presentation slides: five analytical configurations per contrast, and which protein groups are significant in all five. Redraws stage 7; fits nothing. | `results/figures/presentation`, `results/presentation` |
| 10 | `10_conclusion.py` | The conclusion: the delivered analysis and proDA on one coverage-filtered protein set, and what they agree on. Redraws stages 4b and 7; fits nothing. | `results/figures/conclusion`, `results/conclusion` |
| 9 | `09_detection_heatmap.py` | Exploratory coverage: in how many replicates of each condition was each protein actually detected? Counts only — no model, no imputed value, no test. | `results/figures/detection`, `results/detection` |
| 8 | `08_method_comparison.py` | The delivered analysis against two alternatives, per contrast, for discussion: why does Biozentrum report so many more significant proteins than proDA, and what survives all three? Redraws stage 7's tables; fits nothing. | `results/figures/method_comparison`, `results/method_comparison` |
| 6 | `06_export_prone.py` | Hand-off: the unprocessed intensities for the external PRONE normalisation benchmark. | `results/prone_export` |

Two modules hold everything reusable: **`pfx.py`** (loading, alignment, every scientific
calculation) and **`pfxfig.py`** (one style, one palette, all thirteen figures). The stage
scripts contain orchestration and reporting only.

No stage recomputes a ProteoFlux statistic, excludes a protein from any table, or writes
to an input file. Sample 008 is removed from no input; it is held out only in rows and
panels that say so.

## How to run it

```bash
mamba env create -f analysis/environment.yml   -n proteoflux-qc    # Python
mamba env create -f analysis/environment-r.yml -n proteoflux-r     # R + Bioconductor proDA
conda activate proteoflux-qc
export PROTEOFLUX_R="$HOME/miniforge3/envs/proteoflux-r"

cd analysis
PRODA_LOO=1 ./run.sh            # tests, then every stage (~20 min, mostly proDA)
```

On SciCore: `sbatch analysis/submit_hpc.sbatch`. Point it at a different dataset by
editing `analysis/config.yaml`, or pass another config: `./run.sh my_config.yaml`.

Tests alone: `python -m pytest tests -q` (checks on data alignment, scientific
calculations, filter matching, normalisation offsets, plotting categories, the PRONE
export and the reproducibility control).

`results/validation/provenance.yaml` records interpreter and package versions, input
file sizes, thresholds, and the ProteoFlux settings read out of the h5ad.

## Reproducibility control

`run.sh` deliberately does **not** run this. It is a separate control that answers one
question — can the original Biozentrum analysis be reproduced from its own inputs with
its own code? — and it must stay uncontaminated by the filtering and normalisation
experiments above. It needs the ProteoFlux source and an interpreter that can import it.

```bash
git clone --branch v1.10.4 --depth 1 \
    https://github.com/Afanc/proteoflux.git ~/opt/proteoflux-v1.10.4
mamba env create -f analysis/environment-pf.yml -n proteoflux-pf

PYTHONPATH="$HOME/opt/proteoflux-v1.10.4" \
  ~/miniforge3/envs/proteoflux-pf/bin/python \
  analysis/repro_biozentrum.py analysis/config.yaml
```

It starts from `layers['raw']` — the earliest protein-level matrix in the export — and
re-runs log2, median equalisation, `lc_conmed`, the three-condition limma fit, the three
contrasts and BH using ProteoFlux v1.10.4's own code, then compares every protein and
contrast against both delivered exports. Output: `results/reproduction/`, headed by
`REPRODUCIBILITY_REPORT.md`.

**Answer: yes, numerically equivalent within float32 storage precision — not
bit-for-bit.** max |Δlog2FC| 1.4e-6, max |Δq| 5.9e-6, max |Δoffset| 8.0e-7 log2, and the
significant-protein *identities* (not just the counts 1103 / 282 / 641) agree in all
three contrasts. Two caveats are recorded in the report rather than smoothed over: the
imputer's random seed is **not** in the export and was identified only post hoc by
agreement, and everything upstream of protein rollup — identification filtering, peptide
rollup, `directlfq` — cannot be reproduced because the raw MS input was never delivered.

## Figures

Thirteen, all generated by stage 5 from `pfxfig.py`, all 180 mm wide, all as PDF, SVG
and 600-dpi PNG with editable text. Captions are in `results/figures/FIGURES.md`.

**Main — the scientific story**

| | Question |
|---|---|
| `M1_missingness` | How much is missing per run and condition, and how deep did each run go? |
| `M2_preprocessing` | What do the preprocessing stages do, and where do imputed values sit? |
| `M3_pca` | Is the separation of WT, A and B a property of measurement or of imputation? |
| `M4_volcano` | How does ProteoFlux significance relate to measurement coverage? |
| `M5_method_comparison` | Does a missing-aware model support the original results? |
| `M6_examples` | What do the measurements behind these statistics actually look like? |

**Supplementary — methodological diagnostics**

`S1_correlation`, `S2_detection`, `S3_normalisation`, `S4_significance_vs_evidence`,
`S5_filtered_volcano_grid`, `S6_refit_volcano_grid`.

**S5 and S6 are two different objects and are never mixed.**

| | What it does | Statistics shown |
|---|---|---|
| `S5` | *Descriptive.* Contrast-specific >=3/5 coverage, optionally plus the PI exclusions, applied to the delivered ProteoFlux results. The filter changes only which proteins are drawn. | ProteoFlux's own log2FC, p and BH q-value. **Nothing recomputed; BH is not re-applied.** |
| `S6` | *Refit.* Proteins are filtered **before** normalisation, `lc_conmed` imputation and the limma fit, which are then redone on the contrast's own ten runs with ProteoFlux v1.10.4's code. | New estimates. Not filtered original results. |

Re-applying BH inside each smaller testing universe is a third thing. It is an
**exploratory sensitivity check**, kept as the `q_recomputed` /
`significant_recomputed_bh` columns of `analysis_a_by_strategy.csv` and
`analysis_a_per_protein.csv.gz`, and it is drawn in no figure.

`S5` has a hover-enabled companion at `results/figures/interactive/S5_filtered_volcano_grid.html` — one
self-contained 10 MB file, no network needed. Hovering a point gives the protein and gene,
its description, the observed counts in WT/A/B, the fold change, the ProteoFlux q-value and
whether the biological exclusion list matched it. It is for exploration; the static S5 is
the figure of record.

`results/figures/interactive/proteoflux_biozentrum_volcano_filter_comparison.html` is
the same grid under the same definition — ProteoFlux's delivered fold changes and
q-values, nothing recomputed, the filter changing only which proteins are shown. Since S5
became descriptive the two pages carry identical statistics; this one is kept as the
explicitly-named standalone copy and has a hand-edited title, so a rebuild leaves it
alone. Its exact contents are also written beside it as
`proteoflux_biozentrum_volcano_filter_comparison.xlsx` — one row per plotted point, with a
test asserting the sheet and the figure agree panel by panel.

**Presentation slides — stage 11, three contrasts**

`results/figures/presentation/overlap_five_approaches_<contrast>.{pdf,svg,png,html}` is a
16:9 slide: five volcano plots in a 2x3 grid plus an overlap summary in the sixth
position. The five configurations are A original normalisation + limma as delivered,
B common-reference + limma with the coverage and biological filters, C the delivered
analysis with those same filters, D original normalisation + proDA, E common-reference
+ proDA. **The filter on B and C is descriptive**, so A and C carry identical statistics
and differ only in which groups are shown; **no coverage- or biology-filtered proDA fit
exists in this project**, so D and E are unfiltered and the five panels do not share one
tested universe. Each panel states what it tested. Protein groups significant in all five
are haloed in every panel. Overlap is assessed only among groups with a valid result in
all five. Tables: `results/presentation/overlap_summary.csv` and
`overlap_five_<contrast>.csv`.

**Conclusion — stage 10, three contrasts**

`results/figures/conclusion/filtered_biozentrum_vs_proda_<contrast>.{pdf,svg,png,html}`
is the summary figure: three panels, A the delivered ProteoFlux result on the
contrast-specific >=3/5 coverage-filtered set, B proDA on exactly the same proteins,
C the overlap of the two hit lists. The filter is descriptive — it changes only which
proteins are drawn — so panel A reproduces S5's `Contrast-specific >=3/5` panel exactly,
and each method keeps its own fold change and q-value. Points significant under both are
ringed in A and B. The HTML adds hover and lists the agreed proteins beneath the panels;
`results/conclusion/agreed_<contrast>.csv` and `agreement_summary.csv` are the same
content as tables.

**Detection heatmaps — stage 9, three contrasts**

`results/figures/detection/detection_heatmap_<contrast>.{pdf,svg,png,html}` places every
one of the 3582 protein groups in exactly one cell of a 6x6 grid: how many of the five
reference replicates detected it against how many of the five comparison replicates.
Detection means a quantified value in `layers['raw']`, which holds no zeros at all, so
"not measured" and "measured as zero" cannot be confused; the imputed matrix is never
read. Proteins detected in neither of a contrast's two conditions are kept, in cell 0,0.
The HTML is clickable: choose a cell and it lists those proteins with their replicate
intensities (`Not detected` where there is no measurement), the median of the observed
values only, and the existing Biozentrum, common-reference and proDA statistics
(`Not estimable` where that analysis could not fit them), searchable, sortable and
exportable as CSV. `results/detection/detection_cells_<contrast>.csv` is the same
assignment as a flat table. Nothing here is a test of differential abundance, and
non-detection is not evidence of biological absence.

**Method comparison — stage 8, three contrasts, one design**

`results/figures/method_comparison/biozentrum_normalization_proda_comparison_<contrast>.{pdf,svg,png,html}`
puts three of the 2x2's four analyses side by side: Biozentrum (A), common-reference
normalisation (B) and proDA (C). Five panels — three volcanoes, an UpSet of the seven
significance combinations, and the measurement-coverage composition of each hit list.
`A_vs_WT` is the primary figure; the other two are supplementary. The fourth analysis,
common-reference + proDA (D), is carried in the hover and the workbook as a sensitivity
column and is deliberately not in the three-panel figure.

Every statistic is the named method's own. Nothing is recomputed, no BH is re-applied,
no protein is filtered before plotting, and the PI exclusions and the >=3/5 coverage rule
annotate only. A protein a method could not estimate is absent from that method's panel
and is labelled `not estimable` rather than drawn at zero. Captions are in
`results/figures/method_comparison/CAPTIONS.md`; the full tables, the seven overlap
classes and the robust candidates are in
`results/method_comparison/method_comparison.xlsx`.

`results/figures/interactive/two_by_two.html` is a one-page interactive summary of the
2x2 — the counts, the fold-change agreement, the hit-list composition and the 16 robust
proteins, with the controls stated at the top. 5.9 MB, self-contained, built from the same
tables as T1-T3; made for showing to people rather than printing.
Each supports a claim made in the main set rather than making one of its own.

**Filtering — stages 4 and 4b, in the order a reader needs them**

| | Headline |
|---|---|
| `F1_normalisation` | Coverage filtering moves the normalisation reference by condition; biological exclusions leave it unchanged. |
| `F2_missingness` | Detection probability rises with abundance, and condition A detects least at matched abundance. |
| `F3_differential` | Filtering the published results removes a minority of the hits; refitting after filtering removes almost all of them. |

Each headline is re-derived from the analysis tables by `tests/test_figures.py`
and the test fails if it stops being true. The full 3x4 volcano grids behind F3
are supplementary (`S5`, `S6`), one per statistical model.

**Significance.** Stages 5 (S5/S6), 8, 10 and 11 all call a protein group significant
at **q < 0.05 and |log2 fold change| >= 1**, the rule `config.yaml` states and the dotted
guides mark. Stage 5's F1-F3 and stage 7's T1-T3 report the **q-only** counts alongside,
because the published ProteoFlux hit list is q-only and the two have to stay comparable;
every table carries both columns.

Colour means one thing throughout: **hue is condition** (WT `#2B2B2B`, A `#0072B2`,
B `#E69F00`). Observation coverage shares one accent hue split by fill. Continuous maps
use a single-hue ramp. `#B02418` is annotation only. Every data colour is Okabe-Ito, and
stage 5 refuses to run if that contract breaks.

## What the analysis established

Full argument in `analysis/reports/`; start with `03_differential_reanalysis.md`.

**Reasonably settled**

- **Ten protein groups decrease in A relative to WT by 3.3–5.6-fold.** Measured in at
  least 4 of 5 runs on both sides, significant in at least 3 of 4 proDA analyses, and
  agreed on by both statistical methods.
- **The original hit list is not supported.** Significant proteins fall from 1103 to ~10
  for A vs WT. This is not proDA being strict: on the 2117 proteins measured in every
  run, where no model handles a missing value, an ordinary t-test finds 0 and proDA 3,
  while ProteoFlux reports 408. The excess is present even where nothing was imputed.
- **The condition clustering in the analysis matrix comes from imputed cells.** Proteins
  with no imputed value give a silhouette of 0.07; those containing one give 0.93.
- **Condition A detects fewer proteins than WT and B at matched abundance**, and no
  protein is detected only in A.
- **Median normalisation over each run's own observed set biases A downward**, because
  the A runs lack a low-abundance tail. The A vs WT shift moves from −0.38 to +0.08 log2
  under a shared-protein reference.
- **A coverage filter changes the conclusion; the PI's biological exclusion list does
  not.** Requiring 3 observed values in **both conditions of each contrast** leaves 2813
  protein groups for A vs WT, 3213 for B vs WT and 2804 for A vs B, and of the published
  hits it retains 637 of 1103 (A vs WT), 53 of 282 (B vs WT) and 271 of 641 (A vs B) —
  ProteoFlux's own q-values throughout, nothing re-corrected
  (`results/filtering/contrast/analysis_a_by_strategy.csv`). Filtering also shifts the
  per-run normalisation offsets condition-specifically — A up by a median 0.28 log2 while
  WT and B move down — so ProteoFlux fold changes cannot be reused on a *refitted*
  filtered set; that is what S6 is for. The 20 biological rules match 152 proteins, move
  no offset by more than 0.031 log2, and change no fold change by more than 0.1 log2.
  *(Historical: the earlier global rule — 3 observations in every one of the three
  conditions — left 2802 proteins and 633 of the A vs WT hits, 408 after re-applying BH
  inside that universe. Kept in `results/filtering/differential_by_strategy.csv` for
  comparison; superseded by the contrast-specific rule above.)*
- **Missingness tracks abundance.** Of proteins seen in at most 2 of 5 runs of a
  condition, 84–93% are low-abundance in the other two conditions. Only 32 proteins are
  absent from one condition while fully observed in both others, and none of those are
  high-abundance.
- **The experiment is underpowered** for the effects it contains: at 5 vs 5 with a median
  SE near 0.3 log2, BH over 3582 tests needs about a 3-fold change, while the median
  well-measured effect is 1.3-fold.

**Still open**

- Whether condition A's deficit is biological or technical. Every normalisation removes
  the global component by construction, so no reanalysis of this matrix can decide it.
- Whether proteins never detected in A are absent or below the detection limit.
- Whether the 2117 shared proteins used as the alternative normalisation reference are
  themselves shifted by treatment.
- Run 008 is the 2nd most influential of 15 under proDA, behind a WT run, so it is kept;
  but whether it is a failed injection is unresolved.

**The most informative next step** is an orthogonal, non-MS measure of total protein per
parasite for condition A. It is the only thing that separates the two live explanations,
and it determines how every A fold change should be read.

## Layout

```
20261014-145614_NS001_proteoflux_{results.h5ad,table.xlsx}   primary data, untracked
analysis/
  pfx.py pfxfig.py                 the two reusable modules
  01_validate_qc.py 02_preprocessing.py 03_differential.py 04_filtering.py
  04b_contrast_filtering.py pf_refit.py
  07_two_by_two.py 07b_two_by_two_compare.py repro_biozentrum.py
  05_figures.py
  06_export_prone.py               hand-off for the external PRONE tool
  repro_biozentrum.py              reproducibility control (not in run.sh)
  proda_fit.R                      one proDA fit, all three contrasts
  config.yaml run.sh submit_hpc.sbatch
  environment.yml environment-r.yml environment-pf.yml
  tests/                           test_data.py test_stats.py test_filtering.py
                                   test_contrast_filtering.py test_two_by_two.py
                                   test_reproduction.py
                                   test_figures.py test_reproduction.py
  reports/                         the authored scientific reports (see its README)
results/                           generated, untracked, rebuilt by run.sh
```
