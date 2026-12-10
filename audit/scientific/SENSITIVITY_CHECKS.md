# Sensitivity checks: proDA degrees of freedom, design, and normalisation estimator

2026-12-10. The scripts and outputs are in `sensitivity/`. New proDA fits: the 6 pairwise fits (§2) and the 60 pairwise leave-one-out refits (§5). Nothing existing was modified.

Tags: **[V]** verified in code or by computation; **[I]** interpretation. Triples are A vs WT / B vs WT / A vs B. "Significant" means q < 0.05 and |log₂FC| ≥ 1.

## 1. proDA degrees of freedom (installed proDA 1.24.0)

**[V] What the code does:**
- `test_diff()` calls `run_wald_parameter_test()`, which sets `diff_df <- nrow(design) - ncol(design)` and computes `pval <- pt(t_stat, df = diff_df)`. Every protein therefore gets the same df: 15 − 3 = **12** in the three-condition fit, and 10 − 2 = 8 in a pairwise fit. The function source was printed from the installed package.
- `pd_lm.fit()` *does* compute a per-protein df: `calculate_sigma2_parameters()` gives `df_approx = n_approx − p + variance_prior_df`. This value is returned by `feature_parameters(fit)$df` and **never used by the test**. For the three-observation proteins it is about 4.0 (`all`) and 2.6 (`cc`); for fully detected proteins it is 16.0 (`all`) and 14.6 (`cc`).

**[V] How missingness, moderation and uncertainty enter the test.** They enter only through the standard error:
- the coefficient variance is the inverse Hessian of a penalised likelihood
- that likelihood includes the dropout-curve probability of each missing value, the location prior (t, df 3) and the variance prior
- the variance is skew-corrected (`calculate_skew_correction_factors`)
- sparse proteins get about twice the median SE (0.61–0.65 against 0.31), but not fewer df

**[V] The documentation does not match the code.** `?test_diff` describes the `df` column as "the sum of the number of samples the protein was observed in, the amount of information contained in the missing values, and the degrees of freedom of the variance prior". That is `feature_parameters()$df`. The column actually returned is n − p.

**[I] Was this intended?** It cannot be settled from the package itself; the NEWS file has no entry about it. The authors' benchmark reports FDR control with the released behaviour. The practical effect, computed by re-evaluating the existing t-statistics with the per-protein df (no refit; `design_comparison_summary.csv`), cuts both ways:
- **For well-observed proteins it makes the test conservative.** With per-protein df, `all`·proDA A vs WT would have 56 hits instead of 18.
- **For sparse proteins it makes the test anti-conservative.** With per-protein df, the coverage-excluded calls lose significance: PF3D7_1028900 goes to q 0.12–0.39 and PF3D7_0414500 to q 0.17–0.61. This supports keeping the ≥3/5 rule.
- **Recommendation:** use proDA as released, and state this behaviour in the methods. Do not substitute the per-protein df.

## 2. Pairwise proDA fits

`pairwise_proda.R` fits each contrast on its own 10 runs. It uses the existing normalised matrices unchanged and the same settings and seed as `analysis/proda_fit.R`, with BH over 3582 proteins.

| | A vs WT | B vs WT | A vs B |
|---|---|---|---|
| Significant, three-condition, `all` / `cc` | 18 / 13 | 2 / 18 | 8 / 10 |
| Significant, pairwise, `all` / `cc` | **0 / 0** | 1 / 1 | 9 / 17 |
| Minimum pairwise q, `all` / `cc` | 0.22 / 0.25 | 0.038 / 0.031 | <0.001 |
| Median SE ratio, pairwise / three-condition (proteins ≥3/5) | 1.16 / 1.13 | 0.96 / 1.11 | 0.88 / 0.72 |
| Pearson r of log₂FC, pairwise vs three-condition | 0.999 | 1.000 | 0.998 |
| Robust candidates (both normalisations, ≥3/5) | **10 → 0** | **1 → 0** | 5 → 6 |

- **[V] Fold changes do not depend on the design.** The median |Δlog₂FC| is at most 0.002. The design changes only the standard errors and the df.
- **[V] Why the designs disagree: unequal variance between conditions.** Median within-condition variance on the 2117 proteins detected in every run (observed values only, no model; `variance_by_condition.csv`):

| Normalisation | WT | A | B |
|---|---|---|---|
| `all` | 0.276 | 0.208 (0.080 without 008) | 0.064 |
| `cc` | 0.266 | **0.039** | 0.061 |

  - WT is the most variable condition. Its variance is 0.17–0.33 whichever WT run is left out, so it is not one run (`variance_leave_one_run_out.csv`).
  - **[V, algebra]** With equal group sizes, a two-group pooled variance (s₁² + s₂²)/2 gives exactly the Welch standard error for that pair. The three-condition model instead uses about (s²_WT + s²_A + s²_B)/3. Because B, and A under `cc`, are much less variable than WT, this **underestimates the SE of contrasts involving WT** and **overestimates it for A vs B**. That is exactly the direction observed. Strictly this holds for complete data without moderation; proDA's priors and dropout model modify it.
- **A vs WT.** The 10 core proteins keep identical fold changes and remain the top of the ranking: pairwise raw p is 0.0002–0.001 under `all`. Their pairwise q-values, however, are 0.22–0.26. Of the drop from 18 to 0, re-evaluating the pairwise t with 12 df recovers only 6 (`all`) and 3 (`cc`). The larger standard error dominates, and the df loss (12 → 8) accounts for the rest.
- **B vs WT.** The jump from 2 to 18 between normalisations (audit §4) **disappears in the pairwise fits: 1 and 1**. The only hit left is PF3D7_1028900, the protein detected in one run per condition, which fails coverage. The three-condition instability came from condition A's normalisation changing the pooled variance. **[I]** B vs WT has no robust result under any design.
- **A vs B.** The pairwise fits find more hits, as the variance argument predicts.
  - The pairwise candidates are all five three-condition candidates plus PF3D7_1479000 (acyl-CoA synthetase, detected in ≥3/5 runs, not on the PI list).
  - Four of the six are on the PI list (rifins and stevor).
  - Exact lists are in `design_comparison_candidates.csv`; per-protein values are in `design_comparison_proteins.csv`.

## 3. Normalisation estimator: ProteoFlux intersection median against proDA `median_normalization(spike_in_rows=)`

`normalisation_estimator.py` and `.R` apply both estimators to `layers['lognorm']`, using the same 2117 reference proteins.
- **[V]** The two estimators differ by design. ProteoFlux shifts each run by its own reference median. proDA shifts each run by the median of (value − row mean).
- After centring, the per-run shifts agree within 0.06 log₂ except **run 002 (0.24)**; the SD of the difference is 0.076.
- The implied fold-change shift is **−0.070 / −0.034 / −0.036 log₂**, against 0.47 between `all` and `cc`.
- **[I]** This does not justify replacing the estimator or investigating further. It is about 15% of the normalisation effect, and it pushes A vs WT decreases slightly further down. Mention it as a known estimator difference.

## 4. Welch t-test on fully detected proteins (methodological control)

`welch_control.py` → `welch_control_summary.csv`, `welch_control_proteins.csv.gz`.
- **Universe:** proteins observed in all 5 runs of both compared conditions, so no model handles a missing value. That is 2124 / 2736 / 2130 proteins.
- **Test:** an ordinary Welch t-test, with no moderation, no prior and no dropout model.
- **Role:** a control on the variance model. It selects no candidate. Its BH correction is over the fully detected universe only.

| | A vs WT | B vs WT | A vs B |
|---|---|---|---|
| Median SE ratio, pairwise proDA / Welch, `all` / `cc` | 1.01 / 1.00 | 0.98 / 0.98 | 1.02 / 1.02 |
| Median SE ratio, three-condition proDA / Welch, `all` / `cc` | **0.88 / 0.91** | 1.03 / 0.89 | **1.15 / 1.52** |
| Spearman of −log₁₀p with Welch, pairwise | 0.990 / 0.975 | 0.976 / 0.973 | 0.955 / 0.985 |
| Spearman of −log₁₀p with Welch, three-condition | 0.991 / 0.974 | 0.940 / 0.966 | 0.860 / 0.940 |
| Significant within this universe: Welch | 0 / 0 | 0 / 0 | 2 / 2 |
| Significant within this universe: pairwise proDA | 0 / 0 | 0 / 0 | 2 / 4 |
| Significant within this universe: three-condition proDA | 3 / 2 | 0 / 0 | 2 / 1 |

- **[V] Where every value is observed, pairwise proDA behaves like a Welch test.** Its median SE is within about 2% of Welch's (0.98–1.02) in every contrast and normalisation.
- **[V] The three-condition fit does not.** It gives a smaller SE than Welch for A vs WT, and a larger one for A vs B (up to 1.52× under `cc`). This is the direction the variance algebra in §2 predicts.
- **[V] Welch finds no A vs WT protein significant.** Three of the ten exploratory A vs WT candidates are fully detected. Their Welch p under `cc` is 0.00040–0.0010, of the same order as their pairwise proDA raw p (0.00011–0.00034).
- **[I] This supports pairwise as the primary design** on the proteins where the comparison is cleanest. It is agreement between methods on the same data, not independent validation.
- Pairwise proDA and Welch fold changes differ by at most 0.51 log₂ on this universe. **[I]** Not investigated further: proDA's location prior shrinks the estimates slightly; this is expected behaviour.

## 5. Leave-one-out under the primary model

`pairwise_loo.R` → `pairwise_loo_results_<contrast>.tsv.gz`.
- **What it fits:** for each contrast and normalisation, each of the 10 runs is left out in turn and pairwise proDA is refitted: 60 fits, with the same settings as §2.
- **What it replaces:** the earlier leave-one-out was three-condition and `all` only (`results/differential/loo/`). It stays unchanged, but it is no longer the reported stability.

Significant proteins per refit (minimum / median / maximum over the 10):

| | A vs WT | B vs WT | A vs B |
|---|---|---|---|
| `cc` | 0 / 0 / 4 | 0 / 0 / 9 | 9 / 11.5 / 26 |
| `all` | 0 / 0 / 0 | 0 / 0 / 9 | 1 / 6.5 / 18 |

- **A vs WT reaches any hit only when WT run 001 or 002 is left out** (`cc`: 4 and 3 hits). This is consistent with the WT heterogeneity in §2.
- **Per-protein values are in `final_categories.csv`** (columns `loo_<norm>_*`):
  - the number of refits significant
  - the number keeping |log₂FC| ≥ 1 in the same direction
  - the maximum |Δlog₂FC| and the maximum p
