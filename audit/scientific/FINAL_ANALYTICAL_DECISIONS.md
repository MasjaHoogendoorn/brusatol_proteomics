# Final analytical decisions: NS001 brusatol differential abundance

Status 2026-12-10: **agreed.** Pairwise proDA is primary; the decision was taken after the sensitivity checks. Nothing is implemented in the pipeline yet; `RESTRUCTURING_PLAN.md` is the proposal for that.

**Evidence:**
- `SCIENTIFIC_AUDIT.md`
- `COVERAGE_ASSESSMENT.md`
- `SENSITIVITY_CHECKS.md`

**Tables:**
- `final_categories.csv`
- `final_candidate_table.csv`
- `acyl_coa_synthetases.csv`

All three are built by `final_results.py`.

**Conventions:**
- Triples are A vs WT / B vs WT / A vs B.
- "Significant" means q < 0.05 and |log₂FC| ≥ 1.
- `cc` is the common-reference normalisation and `all` is the original ProteoFlux normalisation.

## 1. Decisions

| Decision | Choice | Evidence |
|---|---|---|
| Primary normalisation | Common reference: per-run median over the 2117 proteins detected in all 15 runs (ProteoFlux `median_equalization_intersection`), with the shift applied to all 3582 | Audit §3 |
| Sensitivity normalisation | Original ProteoFlux `median_equalization` (`all`) | Required to define robustness |
| **Primary model** | **Pairwise proDA**: one fit per contrast on that contrast's 10 runs. proDA 1.24.0, default priors, no imputation, no pre-filter, as released (df = n − p) | Sensitivity §1–2, §4 |
| Sensitivity model | Three-condition proDA (one fit, 15 runs) | Sensitivity §2 |
| Why pairwise | Replicate variance differs strongly between conditions (median on the complete proteins under `cc`: WT 0.266, A 0.039, B 0.061). A shared variance understates the SE of contrasts involving WT. The Welch control on fully detected proteins agrees with pairwise proDA and not with the three-condition fit | Sensitivity §2, §4 |
| Normalisation estimator | ProteoFlux's intersection median; proDA `median_normalization(spike_in_rows=)` recorded as a known difference | Sensitivity §3 |
| Multiple testing | BH per contrast over all 3582 protein groups | |
| Thresholds | q < 0.05 and \|log₂FC\| ≥ 1, the cutoff applied after the test (not TREAT) | config.yaml |
| Normalisation-robust candidate | Significant under **both** pairwise normalisations, same direction, ≥3/5 detected in both conditions | Coverage §4 |
| Annotations, never criteria | **Pairwise** leave-one-out (10 refits per contrast and normalisation): number significant, number keeping \|log₂FC\| ≥ 1 in the same direction, max \|Δlog₂FC\|. Also detection counts, peptides per run, Welch p (fully detected proteins only), and the three-condition q | Sensitivity §5 |
| PI exclusion list | Annotation only | Audit §5 |
| Welch t-test | **Methodological control only**; selects nothing | Sensitivity §4 |
| Original Biozentrum filtering analyses | Kept unchanged, as the demonstration of the limits of the imputation-based approach | |

## 2. Reporting categories (primary model)

Each protein is assigned to the first category it meets, in this order.

| # | Category | Rule | A vs WT | B vs WT | A vs B |
|---|---|---|---|---|---|
| 1 | **Statistically significant, normalisation-robust** | Significant under both pairwise normalisations, same direction, ≥3/5 in both | **0** | **0** | **6** |
| 2 | Normalisation-dependent | Significant under one pairwise normalisation only, ≥3/5 | 0 | 0 | 3 |
| 3 | Sparsely quantified | Significant under either normalisation, <3/5 in at least one condition. The fold change is model-estimated but poorly supported by observed measurements | 0 | 1 | 8 |
| 4 | **Exploratory** | Not significant under the primary model. It must still have \|log₂FC\| ≥ 1 in the same direction under both pairwise normalisations, ≥3/5, and be normalisation-robust under the three-condition sensitivity model | **10** | 1 | 0 |
| 5 | Presence/absence | 0/5 in one condition and ≥4/5 in the other; descriptive, with no test and no fold change | 56 | 25 | 61 |

- **The exploratory rule is traceable, not ad hoc.** It is exactly the earlier agreed candidate definition, evaluated under the model that is now a sensitivity analysis. The B vs WT exploratory protein is MDV1 (PF3D7_1216500): log₂FC −2.29, pairwise q 0.14. The B vs WT sparse protein is PF3D7_1028900, detected in one run per condition (`COVERAGE_ASSESSMENT.md`).
- **The three normalisation-dependent A vs B proteins** are significant under `cc` only:
  - PF3D7_1373400, rifin
  - PF3D7_0114500, uncharacterised
  - PF3D7_0937500, rifin

## 3. Candidate table

These are the pairwise proDA results. The detection counts give observed runs out of 5, and peptides are the median detected per run. `LOO` is the pairwise leave-one-out under `cc`, given as:
- significant out of 10 refits
- refits keeping |log₂FC| ≥ 1 in the same direction, out of 10
- maximum |Δlog₂FC|

**Robust A vs B candidates (category 1).** A positive fold change means higher in A.

| Protein | Description | Detected A / B | Peptides A / B | log₂FC `cc` (q) | log₂FC `all` (q) | Three-condition q `cc` / `all` | LOO `cc` | PI flag |
|---|---|---|---|---|---|---|---|---|
| PF3D7_0401900 | Acyl-CoA synthetase | 4 / 3 | 7 / 1 | +2.99 (0.0015) | +2.63 (0.0093) | 0.0019 / 0.011 | 10, 10, 0.18 | – |
| PF3D7_0222600 | Rifin | 5 / 5 | 1 / 1 | +2.98 (0.0028) | +2.48 (0.0093) | 0.013 / 0.021 | 10, 10, 0.23 | Rifin |
| PF3D7_1479000 (+ ACOAL `Q9U8K3`) | Acyl-CoA synthetase | 3 / 5 | 1 / 13 | −1.26 (0.019) | −1.81 (0.019) | 0.13 / 0.017 | 7, 10, 0.15 | – |
| PF3D7_0201300 | Stevor | 4 / 5 | 2 / 2 | −1.82 (0.040) | −2.17 (0.030) | 0.046 / 0.014 | **1**, 10, 0.21 | Stevor |
| PF3D7_0600500 | Rifin | 5 / 5 | 2 / 2 | −2.18 (0.0053) | −2.66 (0.013) | 0.047 / 0.017 | 10, 10, 0.15 | Rifin |
| PF3D7_1254700 | Rifin | 4 / 4 | 1 / 1 | −3.58 (0.0022) | −3.92 (0.0051) | 0.011 / 0.0051 | 10, 10, 0.21 | Rifin |

**Exploratory A vs WT candidates (category 4).** All are lower in A.

| Protein | Description | Detected A / WT | Peptides A / WT | log₂FC `cc` (q; raw p) | log₂FC `all` (q) | Three-condition q `cc` / `all` | LOO `cc` | Welch p `cc`* | PI flag |
|---|---|---|---|---|---|---|---|---|---|
| PF3D7_0808900 | Rifin | 4 / 5 | 2 / 6 | −2.17 (0.36; 0.0019) | −2.44 (0.27) | 0.049 / 0.031 | 0, 10, 0.40 | | Rifin |
| PF3D7_0409500 | Uncharacterised | 4 / 5 | 3 / 7 | −2.07 (0.25; 0.00049) | −2.35 (0.22) | 0.041 / 0.025 | 0, 10, 0.22 | | – |
| PF3D7_1102500 | Uncharacterised | 5 / 5 | 7 / 17 | −1.96 (0.25; 0.00011) | −2.38 (0.22) | 0.017 / 0.025 | 0, 10, 0.17 | 0.00074 | – |
| PF3D7_0600300 | Rifin | 4 / 5 | 3 / 6 | −1.95 (0.36; 0.0015) | −2.23 (0.26) | 0.049 / 0.027 | 1, 10, 0.39 | | Rifin |
| P45/48 | Gametocyte surface protein P45/48 | 5 / 5 | 8 / 9 | −1.67 (0.25; 0.00034) | −2.11 (0.22) | 0.049 / 0.025 | 0, 10, 0.16 | 0.00040 | Gametocyte |
| PF3D7_0406200 | Sexual stage-specific protein | 5 / 5 | 3 / 3 | −1.62 (0.25; 0.00020) | −2.07 (0.22) | 0.041 / 0.025 | 0, 10, 0.18 | 0.0010 | **not flagged**† |
| PF3D7_1216500 | Male development gene 1 (MDV1) | 4 / 5 | 7 / 9 | −1.57 (0.25; 0.00041) | −2.03 (0.22) | 0.049 / 0.025 | 1, 10, 0.28 | | MDV1 |
| PF3D7_0215000 | Acyl-CoA synthetase | 4 / 5 | 13 / 20 | −1.54 (0.25; 0.00041) | −1.83 (0.22) | 0.041 / 0.025 | 0, 10, 0.17 | | – |
| PF3D7_0422000 | Steroid dehydrogenase, putative | 4 / 5 | 5 / 8 | −1.41 (0.33; 0.0010) | −1.70 (0.26) | 0.041 / 0.027 | 0, 10, 0.16 | | – |
| PF3D7_0927200 | Zinc finger protein, putative | 4 / 5 | 2 / 5 | −1.40 (0.31; 0.00088) | −1.70 (0.26) | 0.049 / 0.027 | 0, 10, 0.18 | | – |

\* Only for proteins detected in all 10 runs of the contrast, with BH correction not applied; this is a control, not a criterion.
† The PI keyword rules do not match "Sexual stage-specific protein".

**Reading the two tables:**
- **The A vs WT effects are consistent but not statistically supported.**
  - All ten keep a decrease of at least twofold in every one of the 10 leave-one-out refits, with a maximum shift of 0.40 log₂.
  - None reaches q < 0.05 under the primary model: q is 0.25–0.36, raw p 0.00011–0.0019.
  - In the pairwise leave-one-out, A vs WT has no hit in 18 of 20 refits. The exceptions are leaving out WT run 001 or 002 under `cc` (4 and 3 hits). The same picture of a heterogeneous WT group appears in `variance_leave_one_run_out.csv`.
- **Four of the six A vs B candidates are PI-flagged** (three rifins and a stevor), and **four of the ten A vs WT** (two rifins, P45/48, MDV1). Excluding them would leave 2 and 6.
- **PF3D7_0201300 (stevor) is the weakest robust result:**
  - q 0.040 under `cc`
  - significant in only 1 of 10 leave-one-out refits under `cc` (and 3 of 10 under `all`)
  - its effect is kept in all 10
- **The rifin candidates rest on one or two peptides per run** in both conditions.

### The acyl-CoA synthetases

The dataset contains 11 acyl-CoA synthetase protein groups (`acyl_coa_synthetases.csv`).

- **The two A vs B candidates are separate measurements.** No peptide sequence in the ProteoFlux peptide table is assigned to more than one protein group: PF3D7_0401900 is quantified from 8 peptides and PF3D7_1479000 from 14. They are two observations, not one counted twice.
- **They move in opposite directions.** PF3D7_0401900 is higher in A and PF3D7_1479000 is lower in A. In both, WT lies between A and B, so each A vs B difference is the sum of A and B moving apart from WT. Neither moves significantly against WT:

  | Protein | A vs WT (q) | B vs WT (q) |
  |---|---|---|
  | PF3D7_0401900 | +1.29 (0.39) | −1.68 (0.26) |
  | PF3D7_1479000 | −0.57 (0.55) | +0.76 (0.73) |
- **In each, the low condition rests on about one peptide per run and few detections:**
  - PF3D7_0401900 in B: 3/5 runs, median 1 peptide, against 7 in A
  - PF3D7_1479000 in A: 3/5 runs, median 1 peptide, against 13 in B

  ProteoFlux's protein rollup is directLFQ with `directlfq_min_nonan = 1`, so these runs' protein values each come from a single peptide. The drop in peptide count is itself consistent with lower abundance, but the protein value there is weakly measured.
- **It is not a family-wide shift.** The other eight acyl-CoA synthetase groups detected in ≥3/5 runs of A and B change by at most 0.71 log₂ in A vs B, none significantly.
- **A third acyl-CoA synthetase, PF3D7_0215000, is an exploratory A vs WT candidate**: −1.54, with 13 against 20 peptides per run. It does not differ in A vs B (−0.59, q 0.34).
- **[I] Interpretation.** A reciprocal shift between paralogs is biologically plausible, but these data cannot establish it. The fold changes are robust to normalisation and to leaving out runs. The low-side measurements are thin. Of everything in this analysis, these two are the best-defined targets for targeted validation (PRM or western), because neither is on the PI list. This is a recommendation, not evidence.

## 4. Decisions that need the PI or biological input

1. **The PI list:** are rifins, stevors and gametocyte / sexual-stage proteins artefact classes in this experiment, or results? The list flags 4 of 6 robust A vs B and 4 of 10 exploratory A vs WT candidates. Its keyword rules miss PF3D7_0406200, and the 160-against-154 match mismatch is unresolved.
2. **Stage composition:** did the cultures differ in gametocytaemia, synchrony or harvest stage? Several A vs WT decreases are sexual-stage proteins, and WT is the most variable condition.
3. **Total protein per run, injection amount and run order:** these decide whether `cc` (a relative change) is the right reading of condition A.
4. **The presence/absence rule:** 0/5 against ≥4/5.

## 5. Readiness

The analytical decisions are complete. Restructuring can start once `RESTRUCTURING_PLAN.md` is reviewed. Section 06 of the notebook, the biological interpretation, depends on the PI input above and can be written last.
