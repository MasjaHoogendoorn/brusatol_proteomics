# NS001 brusatol: pipeline status audit (2026-12-10)

This is a snapshot taken before the cleanup. Nothing was changed while writing it.
Every number below comes from `README.md`, `analysis/`, or a figure in `results/`.

## 1. Where things stand

| Item | State |
|---|---|
| Inputs | ProteoFlux v1.10.4 export (`*.h5ad` and `*.xlsx`) plus the PI exclusion list `Potential Genes To Remove Based on Biology.xlsx`. All three are untracked. |
| Design | WT, A and B, with 5 runs each (15 runs) and 3582 protein groups |
| Code | `analysis/`: 13 stage scripts, 2 modules, 1 R script, 12 test files, 13,555 lines in total |
| Tests | `pytest tests` in `proteoflux-qc`: **206 passed, 1 skipped** (run today, 110 s) |
| Outputs | `results/` (untracked, 238 MB including inputs) was last written 2026-11-06. Its timestamps match the latest code change (`pfxfig.py`, 2026-11-06 09:52), so it looks current. |
| Git | `brusatol/` has no uncommitted changes. The last brusatol commit is `855ed5e` (2026-11-06). The thesis repo has uncommitted **Co-IPs** changes that are unrelated. |
| Environments | `proteoflux-qc` (Python), `proteoflux-r` (proDA). Stage 4b/7 refits and `repro_biozentrum.py` also need a ProteoFlux v1.10.4 checkout (`proteoflux-pf`). |

## 2. Pipeline structure

`run.sh` runs the tests and then these stages, in this order (the numbers are not sequential):

| Run order | Script | What it does | Fits a model? |
|---|---|---|---|
| 1 | `01_validate_qc.py` | Checks that the two exports agree, records provenance and evidence per contrast | no |
| 2 | `02_preprocessing.py` | Normalisation reference, PCA vs missingness | no |
| 3 | `03_differential.py` + `proda_fit.R` | proDA on all proteins, with optional leave-one-out | **yes (R)** |
| 4 | `04_filtering.py` | Global ≥3/5 filter (**superseded**), normalisation and missingness evidence (still current) | no |
| 4b | `04b_contrast_filtering.py` + `pf_refit.py` | Per-contrast ≥3/5 filter, descriptive (S5) and refit (S6) | **yes (ProteoFlux code)** |
| 7 | `07_two_by_two.py`, `07b_…compare.py` | 2×2 of normalisation reference (all vs complete-case) × method (impute+limma vs proDA) | **yes** |
| 5 | `05_figures.py` | Figures M1–M6, S1–S6, F1–F3, T1–T3 | no |
| 8 | `08_method_comparison.py` | Biozentrum vs common-reference vs proDA, per contrast | no (redraws 7) |
| 9 | `09_detection_heatmap.py` | 6×6 detection-count grid per contrast | no |
| 10 | `10_conclusion.py` | Filtered Biozentrum vs proDA on the same set | no (redraws 4b+7) |
| 11 | `11_presentation_overlap.py` | 16:9 slides comparing five configurations | no (redraws 7) |
| 6 | `06_export_prone.py` | Hand-off to PRONE | no |
| — | `repro_biozentrum.py` | Reproducibility control, **not run by run.sh** | yes |

Shared code is in `pfx.py` (623 lines, loading and calculations) and `pfxfig.py` (**4724 lines, 96 functions**). `pfxfig.py` holds every static figure, every interactive HTML page and the Excel workbooks.

## 3. Figure inventory (`results/figures/`)

| Folder | Content | Formats |
|---|---|---|
| `main/` | M1 missingness, M2 preprocessing, M3 PCA, M4 volcano, M5 method comparison, M6 examples | pdf/svg/png |
| `supplementary/` | S1–S6 (correlation, detection, normalisation, significance vs evidence, filtered grid, refit grid) | pdf/svg/png |
| `filtering/` | F1–F3 | pdf/svg/png |
| `two_by_two/` | T1–T3 | pdf/svg/png |
| `method_comparison/` | one per contrast (3) | + html |
| `conclusion/` | one per contrast (3) | + html |
| `detection/` | one per contrast (3) | + html (clickable) |
| `presentation/` | one 16:9 slide per contrast (3) | + html |
| `interactive/` | S5 companion, Biozentrum volcano page (hand-edited), 2×2 page, and two `*.handsaved-backup.html` | html, xlsx |

In total there are about 30 distinct figures, most in 3 or 4 formats. This is far more than a labmate needs.

## 4. Main scientific result, and where the numbers disagree

From the README and the figures:

- The delivered (Biozentrum/ProteoFlux) analysis calls **1103 / 282 / 641** proteins significant at q < 0.05 alone (A vs WT, B vs WT, A vs B). With |log2FC| ≥ 1 added, A vs WT has **618**.
- After the contrast-specific ≥3/5 coverage filter (descriptive), A vs WT has **254**, or **237** with the PI exclusions added.
- proDA gives roughly **10–18** for A vs WT, depending on definition, almost all lower in A.
- Clustering by condition comes from imputed cells. Condition A detects fewer proteins, and median normalisation biases A downward.

**The headline count for A vs WT is reported differently in different places.** A biologist will see conflicting numbers:

| Where | Number | Definition |
|---|---|---|
| README "Reasonably settled" | "Ten protein groups" / "~10" | proDA, significant in ≥3 of 4 proDA analyses, q-only, plus coverage ≥4/5 |
| M5 panel B | 10 | proDA, 3+ of 4, q-only |
| `conclusion/` A_vs_WT | 17 | both methods agree, filtered set, q + FC |
| `method_comparison/` A_vs_WT | 18 proDA, 16 in all three | unfiltered, q + FC |
| `presentation/` A_vs_WT | 6 | significant in all five configurations |
| README (2×2 page) | "16 robust proteins" | the 2×2 robust definition |

**Decision needed before the labmate notebook:** choose *one* definition of the hit list. The others either become a single sensitivity table or are dropped.

## 5. Housekeeping problems found

1. **README is out of date.**
   - The Layout section omits stages 08–11.
   - It lists `repro_biozentrum.py` twice and `test_reproduction.py` twice.
   - It says "Thirteen figures", but there are now about 30.
   - The stage table is ordered 1, 2, 3, 4, 4b, 7, 5, 11, 10, 9, 8, 6.
2. **`results/reports/` is stale.** It lacks `06_contrast_filtering.md` and `07_two_by_two.md`, which exist in `analysis/reports/`, so the copy step at the end of `run.sh` has not run since those were added.
3. **`.gitignore` comment** points to `results/inventory/provenance.yaml`. The real path is `results/validation/provenance.yaml`.
4. **`config.yaml`** refers to `validate_palette.py`, which does not exist. It also keeps a DEPRECATED `evidence_colors` / `evidence_markers` block "for historical figures fig01-17", and no script reads that block any more.
5. **Stale `analysis/__pycache__`** for deleted modules: `pfqc`, `pfstyle`, `10_figures_publication`, `validate_palette`, `test_proda`, `test_integrity`, `test_figures_publication`, `test_diagnostics`.
6. **Superseded material still lives alongside current material.** Stage 4's global filter, the deprecated colours and the two `handsaved-backup.html` files are examples.
7. **Hand-edited HTML** (`proteoflux_biozentrum_volcano_filter_comparison.html`) is protected from rebuilds by a guard in `pfxfig.write_html_guarded`. This works, but it means a generated output is partly manual.
8. **Numbering of stage scripts** does not match run order (5 runs after 7, 6 runs last).

## 6. Figure quality: specific issues seen

The general style is clean and consistent: Okabe-Ito colours, one colour per condition, editable text.

| Figure | Issues |
|---|---|
| `conclusion/…_A_vs_WT` | The panel C x-axis label is cut off ("\|log₂FC\| ≥" runs off the canvas). The legend sits above and between the panel letters. The panel titles take two lines. Panel C has a lot of empty space. |
| `method_comparison/…_A_vs_WT` | Each subtitle ("n = 3574 tested · …") touches its title. The panel C inset title overlaps the inset frame. Panel letters D and E are at different heights. The small "1" label in panel E floats. A legend sits under the plot, and the figure is 240 mm wide. |
| `presentation/…_A_vs_WT` | The "3574 tested, 8 not" text is overplotted by points in panel A. Only panel C has an x-label in the top row. Panel letters are very small. The text "8 not" / "859 not" is unclear. |
| `main/M5` | **Colour rule broken.** proDA is pink in B but **blue** (condition A's colour) in C. The panel A markers (pink diamonds, open circles) have no legend. Footnote text sits on the canvas. The axis says "log2FC", while other figures write "log₂". |
| `supplementary/S5` | Clear. The four-line footnote on the canvas is long. Axis labels say "log2" and "[-log10]", not subscripts. The x-range differs between rows. |
| `detection/…` | Clear. The title is on the canvas, and there is a large empty left margin. |
| `main/M1` | Good. Minor: "[log2]" is written in plain text, not as a subscript. |

Across figures: explanatory text is printed on the canvas. The Co-IP style guide (`../Co-IPs/figure_style.txt`) says to put explanations in the notebook caption instead. Exponent and subscript notation also varies between figures.

## 7. Target layout (the Co-IPs model)

`../Co-IPs` uses:
- one notebook per experiment (e.g. `FR002_SUN.ipynb`: 54 cells, 24 of them code)
- numbered sections: 00 Overview → 01 Setup (paths, thresholds, design, load) → 02 Data quality → 03 Bait recovery → 04 Differential → 05 Interaction evidence
- all scientific choices in one config cell
- reusable code in a small package (`src/coip/`, 2178 lines)
- `figure_style.txt` and a per-experiment `output/<exp>/README.md`

A proposed brusatol equivalent, `notebooks/NS001_brusatol.ipynb`, for labmates:

| Section | Content | Existing source |
|---|---|---|
| 00 Overview | Design, what the data can and cannot say | README |
| 01 Setup | Config cell, load, input checksums | `pfx.py`, `config.yaml` |
| 02 Data quality | Missingness and depth; detection grid | M1, detection heatmap |
| 03 Normalisation | Why A is shifted, own vs common reference | F1 / T1 / S3 |
| 04 Differential | Delivered result vs proDA on the same filtered set | conclusion figure |
| 05 Hit list | One table of the agreed proteins | `results/conclusion/agreed_*.csv` |
| 06 Limitations | Open questions, next experiment | README "Still open" |

Open choices:
- **(a)** Which hit-list definition is the headline (see §4).
- **(b)** Whether the notebook refits proDA itself (needs R, takes minutes) or reads precomputed tables from the full pipeline.
- **(c)** Whether the full audit pipeline (`analysis/`, all S/F/T figures) stays as the methods backend or is trimmed.
