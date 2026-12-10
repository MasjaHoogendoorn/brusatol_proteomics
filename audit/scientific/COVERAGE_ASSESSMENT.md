# Is the ≥3/5 coverage requirement still needed with proDA?

2026-12-10. Nothing was refit and no threshold was changed. The table is `coverage_assessment.csv`, built by `build_coverage_assessment.py` from `master_<contrast>.csv.gz` (see `SCIENTIFIC_AUDIT.md` §6). It has one row per protein that is significant under both proDA normalisations, with:
- per-run log₂ abundances (NA = not detected)
- detection counts
- fold change and q under `all` and `cc`, and without run 008
- leave-one-out results
- PI status

**Base rule:** q < 0.05 and |log₂FC| ≥ 1 under both `all`·proDA and `cc`·proDA, in the same direction.

Triples are given in the order A vs WT / B vs WT / A vs B. "Detected" counts are the smaller of the two conditions in the contrast.

## 1. Counts

| Coverage requirement | A vs WT | B vs WT | A vs B |
|---|---|---|---|
| none | 10 | 2 | 7 |
| ≥3/5 in both conditions | 10 | 1 | 5 |
| ≥4/5 in both conditions | 10 | 1 | 4 |

- **A vs WT is unaffected.** All 10 proteins are detected in ≥4/5 runs on both sides. The identities are listed in the audit §5 and in the CSV.
- **B vs WT** loses PF3D7_1028900 at ≥3/5.
- **A vs B** loses PF3D7_1028900 and PF3D7_0414500 at ≥3/5, and PF3D7_0401900 at ≥4/5.

## 2. Proteins removed by each requirement

### Removed by ≥3/5: two proteins, three results

All three results rest on **one detected run per condition**. They are removed at any threshold of 2/5 or higher, so this dataset cannot tell ≥2/5 and ≥3/5 apart.

| Protein | Contrast | Detected values (log₂, by run; NA = not detected) | log₂FC `all` / `cc` | q `all` / `cc` | LOO significant (of 15) | LOO max \|Δlog₂FC\| | PI |
|---|---|---|---|---|---|---|---|
| PF3D7_1028900 (`Q8IJB5`), inner membrane complex protein 1m, putative | B vs WT | WT: NA 13.2 NA NA NA; B: NA NA 7.3 NA NA | −5.72 / −5.78 | 0.005 / <0.001 | 13 | **4.69** | excluded (IMC rule) |
| same protein | A vs B | A: NA 13.7 NA NA NA; B: NA NA 7.3 NA NA | +6.19 / +6.36 | 0.002 / <0.001 | 14 | **4.68** | excluded |
| PF3D7_0414500 (`Q8I1U3`), RNA-binding protein, putative | A vs B | A: NA 13.0 NA NA NA; B: NA NA NA NA 8.9 | +4.04 / +4.16 | 0.020 / 0.004 | 12 | **3.02** | not excluded |

- **The B values behind these calls are extreme.** The 7.3 is the single lowest of all 46,613 observed values in the matrix; the 0.1% quantile is 10.55. The 8.9 is one of only 3 values at or below 9. In each case the fold change is essentially one extreme value minus another single value.
- **proDA still makes these calls, with small q-values.** Their standard error is about double the median (0.61–0.65 against 0.31), but the reported df is 12 for these 3-observation proteins (`n_obs` 3, `n_approx` about 3), the same as for fully detected ones. That does not obviously match the documentation's description of df (observed values + information from missing values + prior df). It is recorded as an observation, not investigated.
- **The leave-one-out count does not flag them.** They stay significant in 12–14 of 15 fits, because only one or two of the 15 deletions remove a decisive value. The leave-one-out **maximum fold-change shift** does flag them: 3.0–4.7 log₂, against at most 0.37 for every protein that passes coverage. The count is the wrong stability metric for sparse proteins.

### Additionally removed by ≥4/5

| Protein | Contrast | Values (log₂) | log₂FC `all` / `cc` | q `all` / `cc` | LOO | LOO max \|Δ\| | PI |
|---|---|---|---|---|---|---|---|
| PF3D7_0401900 (`Q8I0V8`), acyl-CoA synthetase | A vs B | A: 15.7 15.8 NA 16.1 15.5; B: 13.1 NA NA 13.6 12.8 | +2.62 / +2.98 | 0.011 / 0.002 | 14 | 0.21 | not excluded |

- The two missing values in B fall where the other B values already are, at the low end (12.8–13.6). This is the dropout pattern proDA is built to model.
- Its stability is among the best in the dataset.
- It is the **only A vs B robust protein not on the PI list**, and the only A vs B protein in the "all five" presentation set.

## 3. Evaluation

- **What the original rule protected against no longer applies.** The rule was introduced against imputed values dominating the estimate. proDA imputes nothing, and with no coverage rule it already ignores the 0/5-in-one class: 0 such proteins pass the base rule.
- **A different risk remains, and the rule catches it.** proDA will make a confident comparison between two single observations. The variance comes from the prior, and in this dataset the decisive observation is an extreme low value. Here the coverage requirement removes exactly the 3 results where this happens, and nothing else at ≥3/5.
- **So the protection is real, not cosmetic**, even though its original rationale (imputation) is gone. One of the two proteins is PI-excluded anyway; the other (PF3D7_0414500) would otherwise enter the robust list on two measurements.
- **≥4/5 removes a well-supported protein and protects against nothing.** PF3D7_0401900 is stable under leave-one-out (max shift 0.21 log₂), consistent across both normalisations and without run 008, and its missing values are low-intensity, which is the pattern proDA models. ≥4/5 changes nothing for A vs WT.
- **What coverage costs.** Proteins with 1–2 detections are not evidence of nothing. They may be biologically interesting, such as near-absence in one condition, but their fold changes cannot be estimated from these data. Excluding them from the *robust* label loses no estimate that the data can support. It should not hide them from the reader.

## 4. Recommendation

**Use coverage as both a strict criterion and an annotation.**

1. **Strict criterion for the "robust" label: keep ≥3/5 in both conditions, as pre-specified.**
   - ≥2/5 would give an identical result here, so nothing in the data argues for changing a pre-specified threshold.
   - ≥4/5 should not be adopted: it removes a stable, unexcluded result and protects against nothing in this dataset.
2. **Annotation:** report the detection tier for every hit (≥4/5, 3/5, <3/5), and show per-run values beside every significant protein.
3. **A separate, visible category instead of silent exclusion:** "significant under proDA but supported by ≤2 detections per condition". It would list the proteins in the table above, with their raw values and a statement that the fold change is not estimable from these data. This is the same group of proteins as the presence/absence candidates in `RECOMMENDATIONS.md` §3, and they should be reported together.
4. **Leave-one-out:** report the maximum |Δlog₂FC| next to the count. The count alone missed every sparse-protein case here.

The original coverage-filtering analyses (S5/S6, and V01–V03 and C10–C12 in `method_configurations.csv`) stay as they are, as the demonstration of what limits the imputation-based Biozentrum analysis. Nothing in this assessment replaces them.
