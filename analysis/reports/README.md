# Scientific reports

Written by hand, versioned here, and copied into `results/` by `run.sh`. They are
the source of truth; `results/` is disposable.

| Report | Question it answers |
|---|---|
| `01_data_audit.md` | Is the ProteoFlux output internally consistent, and what evidence sits behind each statistic? |
| `02_missingness_and_pca.md` | What actually drives the separation between WT, A and B? |
| `03_differential_reanalysis.md` | Which differences survive a model that treats missing values as unknown? **Start here for current conclusions.** |
| `04_figure_standards.md` | The figure and colour contract, and why each earlier version was rejected. |
| `07_two_by_two.md` | Normalisation reference against inference method, on one fixed protein set. **Current recommendation for a primary analysis.** |
| `06_contrast_filtering.md` | Does per-contrast coverage rescue well-measured proteins, and what survives a genuine refit? **Current conclusions on filtering.** |
| `05_filtering.md` | Does filtering the protein set change the normalisation and the differential result, and is missingness explained by abundance? |

Each report was written against a specific run and names the numbers it relies
on. Reports 01 and 02 contain corrections issued by later stages; those are
marked inline rather than silently edited away.
