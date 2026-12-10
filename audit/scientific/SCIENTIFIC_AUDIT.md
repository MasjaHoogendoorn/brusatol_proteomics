# NS001 brusatol: scientific audit before restructuring

2026-12-10. This audit modifies no existing script, configuration, figure or result. It fits no model.

Its tables are built from existing outputs in `results/` by two scripts in this folder:
- `build_audit_tables.py`
- `write_method_configurations.py`

`verification.json` holds 12 checks. Each one confirms that a hit definition rebuilt here is identical, protein for protein, to the list the pipeline itself wrote. All 12 pass.

Notation:
- Count triples are always given in the order **A vs WT / B vs WT / A vs B**.
- "Significant" means q < 0.05 and |log₂FC| ≥ 1 unless a row says otherwise.
- `all` = the per-run median over that run's own detected proteins. This is ProteoFlux's `median_equalization`, the delivered normalisation.
- `cc` = the per-run median over the 2117 proteins detected in all 15 runs (`median_equalization_intersection`), applied to all 3582 proteins.

| File | Content |
|---|---|
| `method_configurations.csv` | 21 configurations: 14 distinct fits or tests (C01–C14) and 7 displays or re-corrections of existing fits (V01–V07) |
| `hit_definition_comparison.csv` | 8 hit definitions × 3 contrasts: criteria, configuration, source code, protein IDs, and pairwise overlaps |
| `proda_configurations.csv` | Every proDA fit: tested, q < 0.05, q + FC, coverage of hits, direction, agreement, leave-one-out |
| `master_<contrast>.csv.gz` | All 3582 protein groups, about 80 columns (see §6) |
| `master_<contrast>_hits_only.csv` | The same rows restricted to proteins in any hit definition, without per-run abundances |

---

## 1. Analytical configurations

The full table is in `method_configurations.csv`. In short, there are **five genuinely different families of analysis**. Everything else displays them, subsets them, or re-corrects their p-values.

| Family | Fits | Distinct because |
|---|---|---|
| 3-condition limma on imputed data (lc_conmed) | C01 delivered (`all`), C02 reproduction (identical), C03 `cc` | Model, imputation, normalisation |
| 3-condition proDA | C04 `all`, C05 `cc`, C06/C07 without run 008, C08 15× leave-one-out | Model; no imputation |
| Pairwise limma refits on imputed data | C09 no filter, C10 coverage-filtered (S6), C11 PI-filtered, C12 both | 10 runs; filtering *before* normalisation, imputation and fit |
| Complete-case tests | C14: t-test and proDA p-values on 2117 proteins | No missing values at all |
| *Untraceable* | C13: "47 hits", a 3-condition refit on 2813 proteins | Appears in report 06 only; **no output file found** |

**Display-only objects** (no new statistic):
- V01: the S5 descriptive filter
- V03: the stage-4 global filter
- V04: the conclusion figure
- V05: the method comparison
- V06: the presentation "five approaches" slide
- V07: the M5 "3+ of 4" panel

**Re-correction only:** V02 re-applies BH inside the filtered set, to the C01 p-values.

**Duplicates.** `two_by_two/proda/proda_all_*` reproduces stage 3's `proda_1_normA_all15` (max |Δlog₂FC| 1.5e-6). `proda_cc_*` reproduces `proda_3_normB_all15` (max |Δlog₂FC| 1.5e-3; two implementations of the same reference). `proda_norm_original_*` and `proda_norm_intersection_*` are byte-identical stale copies under old names. In practice the project has **four** proDA fits plus the leave-one-out refits, not eight.

**Traceability defects found**:
- `filtering/contrast/analysis_a_by_strategy.csv` has a column `significant_q_and_fc` that applies the fold-change rule after **re-applied** BH (215 / 18 / 12). It sits beside `significant_original_q`, while the S5 figure and the conclusion figure use the delivered q (254 / 36 / 99). Anyone quoting the CSV will get the wrong number.
- `11_presentation_overlap.py`: its docstring labels panels B and C the opposite way from the figure and table.
- Report 06 quotes "proDA … found 3 hits for A vs WT". That is the complete-case re-corrected number (C14), not proDA's 18.
- The conclusion panel is titled "proDA, same protein set". It shows the unfiltered C04 fit restricted afterwards; no proDA fit on a filtered set exists.

## 2. Reproduction of the original analysis

Source: `results/reproduction/REPRODUCIBILITY_REPORT.md`, `repro_biozentrum.py`.

- **Method.** The script starts from `layers['raw']` and re-runs log2 → `median_equalization` → `lc_conmed` → the 3-condition limma/eBayes fit → contrasts → neutralisation of fully imputed cells → BH. It **imports ProteoFlux v1.10.4's own functions** (commit `7853d7d`, the version recorded in the file).
- **Agreement.** Max |Δlog₂FC| 1.37e-6, max |Δq| 5.88e-6, max |Δoffset| 7.96e-7 log₂, and all 7117 imputed cells agree within 1.1e-6. The significant **identities** are identical in all three contrasts (Jaccard 1.0; 1103 / 282 / 641). The residuals sit at float32 storage precision.
- **Discrepancies and limits:**
  - The imputation seed (42) is not in the export. It was identified afterwards by sweeping candidate seeds. Wrong seeds still give counts within about 0.5% (1099–1108 for A vs WT), so **only the identity-level and imputed-cell agreement prove the reproduction; the counts alone would not**.
  - Five other imputer parameters were assumed at code defaults. The data confirm them jointly, not individually.
  - Everything upstream of `layers['raw']` cannot be reproduced: identification filtering, peptide rollup and directLFQ.
  - `t_raw` diverges for 16 proteins per contrast, whose unmoderated standard error is about 1e-15. No significance decision depends on it.
- **Verdict.** This is sufficient as a methodological control for everything downstream of protein quantification. It is not a control for the quantification step itself.

## 3. Normalisation and imputation

### Demonstrated by the data

- **Detection in A is lower at matched abundance.** Proteins were binned by their WT abundance. In the lowest WT decile, detection is 60.6% in WT, **22.6% in A** and 55.5% in B; the gap closes only in the top deciles. No protein is detected only in A, against 37 only in WT and 8 only in B. Source: report 02 §4, §6.
- **The `all` normalisation is detection-dependent for this dataset.** In every WT and B run, the median over that run's own detected proteins sits 1.09–1.35 log₂ below the median over the 2117 shared proteins. In the A runs the gap is 0.88 (009), 0.61 (010) and 0.11 (008).
  - On the 2117 proteins detected in every run, A − WT is **−0.384** under `all` and **+0.081** under `cc`. B − WT moves only from +0.090 to +0.040 (report 02 §5).
  - Under `cc`, the A runs' offsets rise by a mean of +0.392 log₂, by up to +1.04 for run 008 (report 07 §2).
  - This is arithmetic: the two references are not the same set of proteins in different runs.
- **The shift moves A fold changes bodily.** Median Δ under `cc` is +0.465 for A vs WT and +0.516 for A vs B, against −0.051 for B vs WT. Under proDA, 1131 A vs WT estimates change sign between the two normalisations, as do 239 for B vs WT and 1384 for A vs B (`master_*`). Most of these sit near zero.
- **The PCA clustering comes from imputed cells.** Silhouette on PC1–2 is 0.82 for the imputed matrix and 0.07 for the 2117 complete-case proteins. It is 0.93 for proteins containing at least one imputed cell. Once run 008 is held out, the complete-case separation has p = 0.379 (report 02 §1, §3). On a fixed well-covered subset, four different imputation methods give silhouettes of 0.045–0.097 (§2), so the effect comes from *what* is imputed, not *how*.
- **Imputation drives the extreme fold changes.** Median |Δlog₂FC| between limma on imputed data and proDA is 0.0066 for proteins with ≥3/5 in both conditions. It is **4.37** for proteins with 0/5 in one condition (report 07 §3).
- **The delivered significance is inflated, including where nothing was imputed.** On the 2117 complete-case proteins, a pooled t-test finds 0 / 0 / 2 and proDA finds 3 / 0 / 2 (BH over 2117), while ProteoFlux reports 408 / 8 / 174 (`complete_case_benchmark.csv`).
  - The delivered fit's eBayes prior has df 2.05. Removing the sparsely detected features raises it to 6.14 on the same 15 runs, and A vs WT falls from 637 to 47 significant proteins (report 06). This supports the stated mechanism: imputed blocks with near-zero variance pull the variance prior down.
  - *Caveat:* the ProteoFlux column uses delivered q (BH over 3582), so its universe is not exactly matched to the other two. The 47 has no output table (C13).

### Hypotheses, not demonstrated

- **Whether A's detection deficit is technical, biological or both.** Possible causes include loading, ion current, or a translation inhibitor genuinely reducing protein content. Every median-based normalisation, `all` and `cc` alike, removes a global shift by construction. These data cannot decide it (reports 02, 03, 07).
- **Whether the 2117 complete-case proteins are, on average, unchanged by treatment.** This is the `cc` assumption. They are the abundant proteins, so an abundance-dependent drug effect could bias the reference.
- **Whether the A vs WT decreases reflect differences in parasite stage composition.**
  - Among the 18 `all`·proDA A vs WT hits, four carry sexual-stage or gametocyte descriptions: Male development gene 1, Gametocyte surface protein P45/48, Sexual stage-specific protein, and Gametocyte exported protein 5. Two more are rifins and one is a Maurer's cleft protein (Pfmc-2TM).
  - This is drawn from the annotation text only and is **not tested**. It is still worth checking, because it would change what a "decrease in A" means.

### The complete-case reference: rationale and limits

- **Rationale.** The reference is the same protein set in every run, so it removes the detection-dependence shown above. The proDA documentation supports normalising on a subset: `median_normalization(X, spike_in_rows=)`, proDA 1.24.0 man page.
- **Limits:**
  - It still assumes that most of that set is unchanged.
  - The set is chosen *by* detection in every run, so it is biased toward abundant, stable proteins.
  - It uses 2117 of 3582 proteins (59%).
  - It cannot recover a global change.
- The stage-2 implementation (`matrix_B_shared`) and ProteoFlux's own `median_equalization_intersection` agree to 1.5e-3 log₂. Equivalence with proDA's own `median_normalization(spike_in_rows=)`, which uses a different estimator (median difference from the row mean), was **not checked**.

## 4. proDA configurations

Source: `proda_configurations.csv`. All fits test all 3582 protein groups (proDA returns an estimate for every one), with BH per contrast over 3582.

| Fit | A vs WT q / q+FC | B vs WT | A vs B | Hits with ≥3/5 in both | Direction of hits | Jaccard vs `all` |
|---|---|---|---|---|---|---|
| C04 `all`, 15 runs | 18 / 18 | 2 / 2 | 8 / 8 | 17, 1, 6 | A vs WT: 18 down; B vs WT: 2 down; A vs B: 4 up, 4 down | 1 |
| C05 `cc`, 15 runs | 14 / 13 | 18 / 18 | 10 / 10 | 11, 10, 5 | A vs WT: 12 down, 1 up; B vs WT: 15 down, 3 up | 0.48, **0.11**, 0.64 |
| C06 `all`, no 008 | 12 | 6 | 6 | 11, 4, 4 | all down except A vs B 3 / 3 | 0.58, 0.33, 0.75 |
| C07 `cc`, no 008 | 1 | 10 | 6 | 1, 5, 3 | | 0.06, 0.20, 0.56 |

- **The fold-change threshold barely matters for proDA.** Every proDA hit except one already has |log₂FC| ≥ 1.15 (q-only and q + FC counts differ by at most 1). proDA 1.24.0's `test_diff()` has no fold-change argument, so the threshold is a cutoff applied after the test, not a TREAT-style test.
- **proDA calls no protein that is undetected in one condition.**
  - In the 0/5-in-one class there are 0 proDA hits in every contrast, against 217 / 83 / 225 for limma on imputed data.
  - proDA's location prior and dropout curve keep those estimates near the prior with wide uncertainty. Median |log₂FC| in that class is 0.89 under proDA versus several log₂ units under imputation (`master_*`; report 07 §3).
  - So information on presence and absence is lost **by the model, not by filtering**. These proteins need a separate, descriptive analysis.
- **Significance is fragile; effect sizes are not.**
  - All 18 `all`·proDA A vs WT hits have q between 0.025 and 0.050.
  - In the 15 leave-one-out fits, A vs WT yields **0 to 39** hits. Leaving out 004, 009 or 010 gives 0; leaving out 002 gives 39.
  - Of the 18 hits, **none** is significant in all 15 leave-one-out fits, and only one (PF3D7_1102500) in 12 or more.
  - In contrast, the leave-one-out fold changes of the 10 core proteins move by at most 0.37 log₂.
  - A vs B is the most stable contrast: 2 hits are significant in all 15 fits and 6 in at least 12.
- **B vs WT significance depends on how condition A is normalised.** This happens even though B vs WT fold changes barely move (−0.051). All three conditions share one variance model. Moving to `cc` lowers the median feature variance (0.231 → 0.171) and the variance prior scale (0.218 → 0.135). The median B vs WT standard error falls from 0.308 to 0.268, and the count rises from 2 to 18. The association is demonstrated; that the shared variance is the full mechanism is inferred.
- **Filtering for proDA.**
  - *After* fitting: re-applying BH to `all`·proDA p-values inside the ≥3/5 set changes the counts only slightly, to 20 / 0 / 6 against 17 / 1 / 6 with the original q. Computed here, exploratory.
  - *Before* fitting: **no proDA fit on a filtered protein set exists** (gap). Filtering before the fit would also remove the low-intensity proteins that inform proDA's dropout curves and priors. That is a design concern; its size here is unmeasured.
  - What filtering removes from view is the 0/5 and 1–2/5 classes: 227 + 542 proteins for A vs WT, which proDA almost never calls anyway (1 hit).
- **Normalisation reference.** See §3 and `RECOMMENDATIONS.md`.

## 5. Reconciling the hit definitions

The definitions are rebuilt exactly; `hit_definition_comparison.csv` holds IDs, criteria, source code and the full overlap matrix.

| | Definition | Selection | A vs WT | B vs WT | A vs B |
|---|---|---|---|---|---|
| D1 | report 03 / README / M5 | q < 0.05 (no FC rule) in ≥3 of 4 stage-3 proDA fits | **10** | 6 | 7 |
| D2 | `all`·proDA | C04, q + FC | **18** | 2 | 8 |
| D3 | method comparison, "all three" | q + FC in C01, C03 and C04; unfiltered; direction not required | **16** | 2 | 8 |
| D4 | conclusion figure | ≥3/5 in both (after the fit) ∩ q + FC in C01 and C04 | **17** | 1 | 6 |
| D5 | presentation, "all five" | q + FC and same direction in C01; C01 and C03 *after coverage + PI exclusion*; C04; C05 | **6** | 0 | 1 |
| D6 | 2×2 robust | q < 0.05 in C01, C03, C04 and C05, same direction, min |FC| ≥ 1, ≥3/5 in both | **10** | 1 | 5 |
| D7 | S6 refit | C10, q < 0.05 | 15 | 14 | 25 |
| D8 | *proposed here* | q + FC in C04 **and** C05, same direction, ≥3/5 in both | 10 | 1 | 5 |

**A vs WT: how the numbers relate.** All are subsets of D2, except D7.
- **The core of 10 is the same protein list in D1, D6 and D8.** It is PF3D7_1102500, 0409500, 0215000, 0406200, 0422000, 0927200, 1216500 (MDV1), P45/48, and two rifins (0600300, 0808900). All 10 are decreases in A of 1.7–2.5 log₂ (`all`), detected in ≥4/5 runs of both conditions, and significant in both normalisations.
- **D5 = 6.** The four PI-excluded members of the core (MDV1, P45/48 and the two rifins) are removed because panels B and C drop excluded proteins. They are *not tested* there, which is different from not significant.
- **D4 = 17** = D2 minus PF3D7_0114000. That protein is detected in only 1/5 A runs, so it falls outside the filtered universe (not tested).
- **D3 = 16** = D2 minus PF3D7_1455400 and PF3D7_0936600. Neither passes q + FC under `cc`·impute (they are not significant there; they were tested).
- **D2 − core = 8.** These proteins are significant in only 1–2 of the 4 stage-3 proDA fits, mostly lost under `cc` or without run 008.
- **D7 shares 12 with D2.** It adds 3 proteins that no proDA fit calls; two of them are higher in A (PF3D7_0316200, PF3D7_0814500).

**B vs WT.**
- There is **no robust result.** The single D6/D8 protein is MDV1 (PF3D7_1216500). It is PI-excluded and significant in only 5 of 15 leave-one-out fits.
- D2's second hit, PF3D7_1028900 (IMC1m, log₂FC −5.7), is detected in 1/5 runs, so it is untested in every filtered definition.
- D1 (6) includes proteins with 1/5 detection, because D1 has no coverage rule.
- D7 (14) overlaps proDA in only 1 protein (`all`) or 4 (D1).

**A vs B.**
- D6 = D8 = 5. Four are rifins or stevors on the PI list; the fifth is the acyl-CoA synthetase PF3D7_0401900, which is up in A. This is the only D5 protein, and it is significant in 14 of 15 leave-one-out fits.
- D4 = 6: D2 minus two proteins detected in 1/5 runs (PF3D7_1028900, PF3D7_0414500).
- D7 = 25, of which 6 are in D2.

**Strengths and limits of each definition.**
- **D1:** robust to normalisation and to run 008, but has no FC or coverage rule and admits proteins detected in 1/5 runs.
- **D2:** a single model with no robustness requirement.
- **D3:** mixes a model that the analysis shows to be inflated (C01, C03) with proDA. Because every proDA hit is also a limma hit (report 07 §3), the limma arms add little information and are not independent evidence.
- **D4:** mixes a descriptive filter with an unfiltered fit.
- **D5:** mixes filtered and unfiltered panels, with no shared tested universe. Its smaller count comes from PI exclusion, not from statistical evidence.
- **D6:** the most stringent, but its two imputation arms are redundant; D8 gives the identical list in all three contrasts.
- **D7:** a different model (pairwise, imputed, filtered before the fit), still imputation-based.

## 6. Protein-level evidence

`master_<contrast>.csv.gz` has one row per protein group (3582), sorted by how many of the definitions D1–D6 include it. Columns:
- Identifiers: gene and description.
- Detection count per condition, `min_detected_in_contrast` and evidence class.
- 15 per-run log₂ abundances (original normalisation; NA = not detected).
- log₂FC and q for C01, C03, C04, C05, C06 and C07.
- The S6 refit and the combined refit.
- `n_of_4_stage3_proda_fits_q005`.
- Leave-one-out: number of the 15 fits in which the protein is significant, and its max |Δlog₂FC|.
- Direction agreement across all six point estimates.
- PI exclusion and the matched rule.
- `in_D1` … `in_D8`.
- `sensitivity_flags`.

"Not tested" and "not significant" are kept apart:
- `estimable_*` is False where limma neutralised a fully imputed contrast (8 / 0 / 37 cells).
- `passes_contrast_coverage_ge3of5` is False where a filtered definition did not test the protein.

**Proteins whose conclusion depends on analytical choices** (`sensitivity_flags`):
- **Normalisation.** These are significant under `all` but not `cc`, or the reverse:
  - A vs WT: 8 of the 18 D2 proteins, for example PF3D7_1016900 (ETRAMP10.3) and PF3D7_0910900.
  - B vs WT: 16 of 18 `cc` hits are not `all` hits (Jaccard 0.11).
- **PI exclusion.** 4 of 10 A vs WT core proteins, the only B vs WT robust protein, and 4 of 5 A vs B core proteins. All of them are removed by name, not by evidence.
- **Coverage.** These proteins are significant in at least one proDA fit with |log₂FC| of 3.5 or more, but detected in 1/5 runs of one condition: PF3D7_1028900 (B vs WT and A vs B), PF3D7_0414500 and PF3D7_0207700. Their leave-one-out |Δlog₂FC| is up to 4.7, the least stable in the dataset.
- **Leave-one-out.** Every A vs WT proDA hit except PF3D7_1102500 is significant in fewer than 12 of 15 fits.

## 7. Evidence gaps

1. There is no total-protein, input or ion-current measurement per run, and no run order or batch. This decides how normalisation should be read.
2. There is no proDA fit on a filtered protein set, and no pairwise proDA fit.
3. Equivalence of `cc` with proDA's own `median_normalization(spike_in_rows=)` is unchecked.
4. C13 ("47") has no output table.
5. Stage composition (gametocyte or sexual-stage content) per culture is unrecorded in the data provided.
6. The PI list mismatch (160 matches expected, 154 found) is still unresolved. The keyword rules also miss related proteins: "gametocyte" does not match "Sexual stage-specific protein" (PF3D7_0406200), which is in the core.
7. No independent validation of any hit exists. Agreement between methods applied to the same data is **not** independent validation.
