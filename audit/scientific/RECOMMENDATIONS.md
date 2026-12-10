# Recommendations: NS001 brusatol differential abundance

These recommendations follow from `SCIENTIFIC_AUDIT.md`; section numbers (§) refer to it. Each one is tagged with its basis:
- **[L]** comes from the literature or official documentation.
- **[D]** is a finding from this dataset.
- **[J]** is a judgement that needs a decision by the scientist.

Nothing here has been implemented, and no threshold has been changed.

## 1. Primary configuration

**proDA on all 3582 protein groups, 15 runs, one three-condition design (`~condition`, reference WT), BH per contrast over all 3582. No filtering before the fit. Significance at q < 0.05 and |log₂FC| ≥ 1, as now.**

- **Why proDA rather than limma on imputed data:**
  - [L] proDA models intensity-dependent dropout instead of imputing it, and its authors report that imputation hides how much information is really available (Ahlmann-Eltze & Anders 2019; proDA 1.24.0 vignette).
  - [D] Here the delivered imputed analysis reports 408 / 8 / 174 hits on proteins that were never imputed, where a t-test finds 0 / 0 / 2.
  - [D] Its fold changes for undetected proteins come from the imputation itself (median |Δ| 4.37 log₂ against proDA).
  - [D] Every proDA hit is also a limma hit, so switching models loses no result that the measurements support.
- **Why no filter before fitting:**
  - [L] proDA estimates its dropout curves and priors from all proteins. Its documentation describes no pre-filter, and its normaliser already ignores missing values.
  - [D] Coverage filtering after the fit changes the proDA hit count only slightly (17 → 20 for A vs WT when BH is re-applied).
  - [D] proDA calls almost nothing in the sparse classes: 0 hits in the 0/5-in-one class and 1 in the 1–2/5 class for A vs WT.
  - So filtering buys little and would remove the low-intensity information the model uses. A filtered proDA fit has never been run, so this cost is reasoned, not measured.
- **Keep the three-condition design as primary, with a pairwise check.** [D] B vs WT significance changes from 2 to 18 when only the normalisation of condition A changes, because the variance model is shared across all three conditions. [J] Do not switch to pairwise fits without checking them first (§3.3).
- **Normalisation: the complete-case reference (`cc`) as primary, the delivered reference (`all`) as the required sensitivity analysis.** [J]
  - [D] The delivered reference depends on detection in this dataset. Its own-observed median gap is 0.11–0.88 log₂ in the A runs against 1.09–1.35 in WT and B. On the proteins detected in every run, A − WT is −0.384 under the delivered reference and +0.081 under the common one.
  - [L] Normalising on a fixed reference set is supported by proDA (`median_normalization(spike_in_rows=)`). Normalisation-method choice materially affects label-free results (Välikangas et al. 2018).
  - **Assumptions:**
    - Both references assume that most of the reference proteins are unchanged.
    - The `cc` reference is the same protein set in every run. It removes a detection-dependent bias that has been demonstrated here, and it adds only the assumption that the 2117 abundant, always-detected proteins are unchanged on average.
  - **This reverses the recommendation in report 07**, which kept `all` because it was the delivered normalisation, and agrees with report 02. The choice does **not** depend on which normalisation gives fewer hits: `cc` gives fewer for A vs WT (13 against 18) but more for B vs WT (18 against 2).
  - If total protein per parasite turns out to differ between conditions (§4), neither reference is valid for a global effect. Both remain valid only for relative changes.

## 2. Robust differential abundance

**Robust** = q < 0.05 and |log₂FC| ≥ 1 under **both** proDA normalisations, in the same direction, with the protein detected in at least 3 of 5 runs of **both** compared conditions. This is definition D8 in `hit_definition_comparison.csv`.

- [D] It selects 10 / 1 / 5 protein groups. These are identical to the 2×2 "robust" list (D6) in every contrast, without relying on the imputed-data fits, which are redundant and not independent.
- Coverage is applied **after** fitting, as an eligibility rule for this label only. It is not a pre-filter.
- The PI exclusion list **annotates and does not filter**. [D] It removes 4 of the 10 A vs WT, the only B vs WT and 4 of the 5 A vs B robust proteins by name alone. Its keyword rules are also incomplete: "Sexual stage-specific protein" PF3D7_0406200 is not matched. [J] The PI should confirm whether these are artefact classes such as variant antigens and stage-composition markers, or results.
- **Always report leave-one-out next to the hit, rather than as a criterion.** [D] Effect sizes are stable (|Δlog₂FC| ≤ 0.37 for the A vs WT core). Significance is not: no A vs WT protein is significant in all 15 leave-one-out fits, and only PF3D7_1102500 is significant in 12 or more. Making leave-one-out a criterion would leave 1 / 0 / 4. Stating it honestly is better than hiding it.
- [L] The |log₂FC| ≥ 1 cutoff is applied after the test. It is not a test against a fold-change threshold (TREAT; McCarthy & Smyth 2009), and proDA 1.24.0's `test_diff()` offers no such test. Keep it as a pre-specified reporting rule. [D] For proDA it is almost never binding.
- Agreement between methods on the same data is **not** validation (§7.7). The word "robust" here means robust to analytical choices only.

## 3. Confidence categories

Categories are useful if they are labelled by **what kind** of evidence they rest on, not by strength:

| Category | Rule | A vs WT / B vs WT / A vs B |
|---|---|---|
| 1 Robust | §2 | 10 / 1 / 5 |
| 2 Normalisation-dependent | significant under the primary normalisation only | `cc` hits not in category 1 |
| 3 Presence/absence candidate | 0 of 5 in one condition and ≥4 of 5 in the other; descriptive, **no p-value, no fold change** | 56 / 25 / 61 |
| Annotation | PI exclusion, leave-one-out count, run-008 sensitivity, coverage tier | columns |

[D] Category 3 is needed because proDA cannot call these proteins: 0 hits in that class. The imputed analysis reported them with fold changes the data cannot support. All 56 A vs WT candidates are absent in A, and none is absent in WT.

## 4. Sensitivity analyses to keep or drop

**Keep:**
- `all`·proDA (normalisation)
- proDA without run 008
- proDA leave-one-out
- The delivered analysis and the reproduction, as *the published comparison*, shown with the composition of its hit list
- One figure showing what imputation does (PCA silhouette, fold-change agreement by coverage)
- The S6 refit as the single example of filtering before the fit

**Drop or merge:**
- The presentation "five approaches" slide: mixed universes and PI filtering (D5)
- The conclusion figure: a descriptive filter mixed with an unfiltered fit (D4)
- The method comparison: superseded by keeping the delivered result as the comparison
- The stage-4 global filter
- The re-applied BH (V02)
- The 2×2's imputation arms, as a hit criterion

Fix before reuse:
- the `significant_q_and_fc` column label
- the presentation docstring
- the untraceable "47"
- the stale `proda_norm_*` copies

## 5. Before the decision is final

1. **[Decides normalisation] Obtain per-run input or total-protein data:** BCA on matched parasite counts, total ion current and injection amount, run order and batch. [D] This is the only information that separates a technical deficit in A from a biological one (reports 02, 03, 07).
2. **Check stage composition.** [D, hypothesis] Several A vs WT decreases are sexual-stage or variant-antigen proteins. Compare established stage markers across conditions (descriptive, from the existing matrix), and ask the lab for gametocytaemia, synchrony and harvest stage. If cultures differ in stage composition, the A vs WT list partly describes that, not drug action.
3. **Run proDA pairwise per contrast** as a sensitivity analysis on the shared variance model (B vs WT goes from 2 to 18).
4. **Check `cc` against proDA's `median_normalization(spike_in_rows = complete cases)`.** The estimators differ.
5. Optionally, fit proDA once on a coverage-filtered set, only to document how its hyperparameters change. This closes the filter-before-fit gap; it is not intended for reporting.
6. **Agree a presence/absence rule with the PI** (category 3), and resolve the PI list mismatch (160 expected matches, 154 found).
7. [D] **Power:** at 5 against 5 with a median standard error of about 0.3 log₂, BH needs about a 3-fold change (report 03). More replicates of A and WT would strengthen the A vs WT claim more than any further reanalysis. Targeted validation (PRM or western) of 3–4 robust proteins would be the first *independent* evidence.

## Decisions for the scientist

1. **Normalisation for the primary fit:** `cc` (recommended here) or `all` (report 07). The robust list is the same either way; only category 2 differs.
2. **The PI list:** annotate (recommended) or filter. Filtering removes most robust hits.
3. **Whether leave-one-out instability is shown as a caveat** (recommended) or enters the robust definition.
4. **Whether B vs WT is reported as having no robust differential abundance.** The current evidence supports saying so.

## References

- Ahlmann-Eltze C, Anders S (2019). proDA: Probabilistic Dropout Analysis for Identifying Differentially Abundant Proteins in Label-Free Mass Spectrometry. *bioRxiv* 661496. doi:10.1101/661496.
- proDA 1.24.0 documentation, as installed in `proteoflux-r`: the Introduction vignette, `?median_normalization` (including `spike_in_rows`, and the assumption that most proteins are unchanged), `?test_diff`, and `?proDA`.
- McCarthy DJ, Smyth GK (2009). Testing significance relative to a fold-change threshold is a TREAT. *Bioinformatics* 25:765–771.
- Bourgon R, Gentleman R, Huber W (2010). Independent filtering increases detection power for high-throughput experiments. *PNAS* 107:9546–9551. This is relevant if a post-fit universe restriction is ever adopted: the filter must be independent of the test statistic under the null, and a per-condition minimum detection under abundance-dependent dropout has not been shown to meet that.
- Lazar C et al. (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *J Proteome Res* 15:1116–1125.
- Välikangas T, Suomi T, Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Brief Bioinform* 19:1–11.
- Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Stat Appl Genet Mol Biol* 3:Article 3.
