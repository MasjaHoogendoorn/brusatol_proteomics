# Scientific reports

Written by hand, versioned here, and copied into `results/` by `run.sh`. They are
the source of truth; `results/` is disposable.

| Report | Question it answers | Status |
|---|---|---|
| `01_data_audit.md` | Is the ProteoFlux output internally consistent, and what evidence sits behind each statistic? | current |
| `02_missingness_and_pca.md` | What actually drives the separation between WT, A and B? | current |
| `03_differential_reanalysis.md` | Which differences survive a model that treats missing values as unknown? **Start here for current conclusions.** | current |
| `04_figure_standards.md` | The figure and colour contract, and why each earlier version was rejected. | current (its "What was wrong" section is a record of rejected versions, under their old F1-F5 names) |
| `06_contrast_filtering.md` | Does per-contrast coverage rescue well-measured proteins, and what survives a genuine refit? **Current conclusions on filtering.** | current |
| `07_two_by_two.md` | Normalisation reference against inference method, on one fixed protein set. **Current recommendation for a primary analysis.** | current |
| `05_filtering.md` | Does filtering the protein set change the normalisation and the differential result, and is missingness explained by abundance? | **partly superseded** — sections 1 and 2 (normalisation, missingness) are current and are not repeated anywhere else; its differential section uses the **global** >=3/5 rule and is superseded by report 06 |

Each report was written against a specific run and names the numbers it relies
on. Reports 01 and 02 contain corrections issued by later stages; those are
marked inline rather than silently edited away.

**Three filtering objects, never mixed** (the rule the reports are written to):

1. **Descriptive filtering** — delivered ProteoFlux statistics, filter changes only
   which proteins are reported. Nothing recomputed, BH not re-applied. Report 06
   section 2; figure S5; `analysis_a_by_strategy.csv` column
   `significant_original_q`.
2. **Refit after filtering** — proteins removed *before* normalisation, imputation
   and the limma fit. New estimates, not filtered original results. Report 06
   section 3; figure S6.
3. **BH re-correction inside the filtered universe** — exploratory sensitivity
   check only. Columns `q_recomputed` / `significant_recomputed_bh`; drawn in no
   figure.

A pairwise refit is never called the original Biozentrum analysis. The reproduced
baseline (3582 proteins, 15 samples, shared three-condition limma fit) lives in
`results/reproduction/` and is the only thing that carries that name.
