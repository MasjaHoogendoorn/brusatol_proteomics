---
title: "NS001 proteomics: analytical choices"
subtitle: "Normalisation, statistical method, model design and reporting criteria"
---

# Purpose of this document

The NS001 data (WT, A and B, five LC-MS/MS runs each; [define WT, A and B]) were first analysed by the Biozentrum Proteomics Core Facility. We then re-analysed them and changed some of the analytical choices. This document explains each choice: what the problem is, which alternatives exist, what our data show, and what we chose and why.

**The primary analysis**

- Median normalisation on a common reference: the {n_complete} proteins measured in all 15 runs determine each run's shift, which is applied to all {n_prot} proteins.
- One proDA model of WT, A and B together, with no imputation. The same test with a separate model per comparison (pairwise proDA) is the sensitivity analysis.
- Benjamini–Hochberg adjustment within each comparison (q-value).
- *Significant*: q < 0.05 and |log2 fold change| ≥ 1.
- *Well quantified*: measured in at least 3 of the 5 runs of both compared conditions.
- *Biological exclusion*: a protein family on the PI's list.

The last two criteria decide which significant proteins are reported as findings (prioritisation). They do not change the fitted fold changes or q-values; nothing is refitted after filtering.

**Three caveats.** First, all choices were made *after* the results of several alternatives had been seen. Choosing an analysis after seeing its results can make findings look more certain than they are, even without any intention to do so (Gelman and Loken, 2014). For this reason the alternatives and their results are reported here and in `analysis_comparison.html`. Second, none of the alternatives can be shown to be correct with these data: there is no known truth (for example, spiked-in proteins) to compare against. The primary analysis is a reasonable choice, not an objectively best one. Third, a significant difference shows an association between condition and protein abundance, not its cause.

Throughout, **Observation** marks what the data show, and **Interpretation** marks what we conclude from it.

## The six analyses compared

We compared six analyses: three statistical approaches, each combined with two normalisations. All six start from the same protein quantities (ProteoFlux 1.10.4, directLFQ). Table 1 shows how many proteins each analysis calls significant. The interactive page `analysis_comparison.html` shows the same analyses as volcano plots.

Table: **Table 1. Significant proteins in the six analyses.** Each cell gives three numbers: all significant proteins (q < 0.05 and at least twofold) / those well quantified / those well quantified and not biological exclusions. A is the Biozentrum's analysis; D is the primary analysis and F the sensitivity analysis.

{table_counts}

**Observation.** The statistical method changes the numbers by more than tenfold, and the normalisation and the design change them severalfold.

**Interpretation.** The choices matter. A conclusion that holds in only one of these analyses depends on that analysis's assumptions.

# 1. Normalisation

## The problem

Runs differ in how much material was loaded and how efficiently it was measured. A run with less material gives lower intensities for all proteins. Normalisation removes these technical differences so that a difference between conditions reflects biology rather than loading.

## The alternatives

Both alternatives we compared add one constant to all log2 intensities of a run (a *shift*). They differ in which proteins are used to calculate it.

- **Median over all proteins (used by the Biozentrum).** For each run, take the median log2 intensity of all proteins measured in that run. Shift each run so that this median is the same in every run. Technically: shift = (median of all measured values) − (median of the run).
- **Median over a common reference (primary).** The same calculation, but using only the {n_complete} proteins measured in all 15 runs. The median therefore always describes the same proteins in every run.

Both assume that most proteins do not change between conditions, so that a difference in the median reflects loading. Other methods exist, for example quantile, variance-stabilising (VSN) or regression-based normalisation; Välikangas et al. (2018) compared them on label-free data. We did not test them here.

**Advantages and limitations.** The all-proteins median uses every measured value. However, it assumes that runs measure comparable sets of proteins. If one run misses many low-abundance proteins, the median of what it *did* measure is pushed up, and the run is shifted too little. The common reference is not affected by which proteins a run missed. However, it relies on {n_complete} proteins ({pct_complete}% of all), which are mostly abundant ones. It assumes that these behave like the rest of the proteome.

## What our data show

**Observation.**

- *Coverage differs between conditions.* The A runs measured fewer proteins (mean {runs_A}, against {runs_WT} for WT and {runs_B} for B). The loss is concentrated among low-abundance proteins. In the lowest tenth by abundance, proteins were measured in {low_A}% of A runs, against {low_WT}% of WT runs and {low_B}% of B runs.
- *The two normalisations shift the A runs differently.* On average, the all-proteins normalisation shifts the A runs up by {shift_all_A} log2 units, while the common reference shifts them up by {shift_cr_A} (Figure 1A). The difference is largest for run 008, the run with the fewest proteins.
- *After the all-proteins normalisation, the proteins measured in every run are lower in A.* Their median is {med_A} in A runs, against {med_WT} in WT and {med_B} in B (Figure 1B). By construction, the common reference makes these medians equal.
- *This offset carries into every fold change involving A.* The median log2 fold change over all proteins is {off_AWT_all} for A vs WT and {off_AB_all} for A vs B with the all-proteins normalisation. With the common reference, the medians are {off_AWT_cr} and {off_AB_cr}. For B vs WT, both are close to 0 ({off_BWT_all} and {off_BWT_cr}).
- *The offset is not a missing-value effect and runs along the whole intensity range.* MA plots (notebook, Figure 3) show the same downward shift in the proteins measured in all runs of both conditions and at every intensity. In a PCA of the proteins measured in all runs (notebook, Figure 2), the largest component separates A runs 008 and 010 with the all-proteins median, but not with the common reference. The common reference shifts run 008 up by a further {diff_008} log2 units and run 010 by {diff_010}, but changes no WT or B run by more than {diff_wtb_max}.
- *Consequences for the results.* With the all-proteins normalisation, all 17 well-quantified significant A vs WT proteins are lower in A; with the common reference, 10 of 11 are. B vs WT has 2 significant proteins with the all-proteins normalisation, but 18 with the common reference (Table 1, analyses C and D). For PF3D7_1479000 (an acyl-CoA synthetase), the A vs B log2 fold change is {acs2_fc_all} (q = {acs2_q_all}) with the all-proteins normalisation, but {acs2_fc_cr} (q = {acs2_q_cr}, not significant) with the common reference. The difference is about the size of the global offset. In contrast, PF3D7_0401900 is significant with both normalisations ({acs1_fc_all}, q = {acs1_q_all}; and {acs1_fc_cr}, q = {acs1_q_cr}).

![**Figure 1. How the two median normalisations treat each run.** (A) The constant added to each run by the all-proteins normalisation (filled circles) and by the common-reference normalisation (open squares). (B) The median log2 intensity of the {n_complete} proteins measured in all 15 runs, in each run after each normalisation. The dashed line is the median over all runs. Runs are coloured by condition.](FIG_normalisation){{width=6.5in}}

**Interpretation.** The A runs probably contained less material or were measured less efficiently, so they lost their faintest proteins. Because the all-proteins median is calculated from the proteins a run measured, it under-corrects these runs. As a result, A ends up about 0.4–0.5 log2 units too low relative to WT and B, assuming that the abundant proteins measured in every run do not truly change. This makes decreases in A easier to detect and increases in A harder. We cannot rule out the alternative, that the abundant proteins truly are lower in A. Neither explanation can be tested with these data.

## What we chose and why

We chose the **median over a common reference**. The all-proteins median depends on which proteins a run measured, and coverage differs systematically between conditions here; the common reference does not depend on coverage, and it removes most of the downward shift of A. This is a judgement, not a proof. Centring the fold changes on zero is partly what the method does by construction: it assumes that most of the {n_complete} reference proteins do not change, and if A truly contains less of many abundant proteins, neither normalisation can show it. A trend with intensity also remains under both. The cost is that our results are no longer on the Biozentrum's normalisation; the results with the all-proteins median are kept as a sensitivity analysis (analysis C, and section 5). A future experiment would benefit from recording protein input per sample, or from spiked-in standards, which would allow the normalisation to be checked.

# 2. Statistical method and missing values

## The problem

Of the {n_prot} proteins, only {n_complete} were measured in all 15 runs. The others have missing values. Most missing values are not random: a protein is more likely to be missing when it is less abundant (Lazar et al., 2016). Any method must decide what a missing value means.

## The alternatives

- **Imputation followed by limma (the Biozentrum's analysis).** Each missing value is replaced by an estimated value, and the completed data are analysed with limma, a linear model that shrinks each protein's variance towards a common value using empirical Bayes (Smyth, 2004; Ritchie et al., 2015). The Biozentrum used ProteoFlux's `lc_conmed` imputer with the settings stored in the result file. Its rule, read from the ProteoFlux source code, is as follows. If the condition has at least one measured value, the missing value is drawn close to the median of the measured values in that condition, with a small random spread. If the condition has no measured value, it is drawn near an estimated detection limit, at the low end of the data. The imputed values are then treated like measurements.
- **proDA (primary).** proDA (Ahlmann-Eltze and Anders, 2019) fits a linear model to the measured values only. It treats a missing value as information that the protein was probably at low intensity. For each run, it estimates how the chance of a value being missing depends on intensity, and uses this in the fit. Nothing is imputed. Like limma, it shrinks variances using empirical Bayes.

Comparing these two analyses changes the statistical method and the treatment of missing values at the same time, so a difference between them cannot be attributed to either alone.

**Advantages and limitations.** Imputation is simple and lets any standard method be used afterwards. But the imputed values are not measurements, and the downstream test does not know which values were invented. A fold change can then rest mostly on imputed values, and the variance can be underestimated. proDA keeps the uncertainty of sparse data in the result. However, it depends on its own model of how values go missing, and it is described in a preprint rather than a peer-reviewed article.

## What our data show

**Observation.**

- *Where a protein was measured in at least one run of each condition, the two methods give almost the same fold change.* The median difference is close to 0 for every level of coverage (Figure 2A).
- *Where a protein was not measured in any run of one condition, they differ greatly.* For A vs WT, there are {n_zero} such proteins, and the fold change with imputation is on average {diff_zero} log2 units lower than with proDA. The imputed detection-limit values determine these fold changes.
- *Many of the Biozentrum's significant proteins rest on few measurements.* Of the Biozentrum's significant proteins (q < 0.05 and at least twofold), {bz_few_AWT} of {bz_all_AWT} for A vs WT, {bz_few_BWT} of {bz_all_BWT} for B vs WT and {bz_few_AB} of {bz_all_AB} for A vs B were measured in fewer than 3 of 5 runs of a condition (Figure 2B). Without a fold-change threshold, the Biozentrum's analysis reports {bzq_AWT}, {bzq_BWT} and {bzq_AB} proteins at q < 0.05.
- *Even among well-quantified proteins, limma with imputation calls many more significant* (Table 1: {lim_wq_AWT} against {proda_wq_AWT} for A vs WT, both on the common reference).

![**Figure 2. What imputation does.** (A) For A vs WT (all-proteins normalisation), the log2 fold change from limma with imputation minus the log2 fold change from proDA. Proteins are grouped by the number of runs (of 5) in which they were measured, in whichever of the two conditions had fewer; n is the number of proteins. Boxes show the middle half of the proteins; whiskers show the range without outliers. (B) The Biozentrum's significant proteins in each comparison: dark, measured in at least 3 of 5 runs of both conditions; light, measured in fewer runs of at least one condition.](FIG_missing_values){{width=6.5in}}

**Interpretation.** When a condition has one or two measured values, the imputer fills the remaining runs with values close to those few, so the condition looks very consistent. Its variance is underestimated, and the test becomes overconfident. When a condition has no measured value, the fold change is set by the imputed detection limit rather than by a measurement. Both effects explain why the imputation-based analysis reports hundreds of proteins that rest on few measurements. A larger share of significant proteins with imputation does not mean more discoveries. It reflects confidence that the data do not support.

## What we chose and why

We chose **proDA without imputation**, because it does not create values that were not measured, and because its uncertainty reflects how many values were measured. The cost is fewer significant proteins, and a dependence on proDA's model of how values go missing. proDA can still call a protein significant when it was measured in only one or two runs of a condition. We therefore label such results as *few measurements* (section 4).

# 3. Statistical design

## The problem

With three conditions there are two ways to test the three comparisons. One model can be fitted to all 15 runs (*three-condition*), or a separate model can be fitted to the 10 runs of each pair of conditions (*pairwise*). The choice matters mainly for how the variance of each protein is estimated.

## The alternatives

- **Three-condition model (primary; also the Biozentrum's design).** One model with WT, A and B. Each protein gets one variance, estimated from the spread within all three conditions. This gives 12 residual degrees of freedom per protein (15 runs minus 3 conditions). The empirical Bayes prior on the variances is also estimated from all runs (prior scale {prior_three_scale}, prior degrees of freedom {prior_three_df}).
- **Pairwise models (sensitivity analysis).** One model per comparison, using only the two conditions compared. Each protein's variance comes from those two conditions only, with 8 residual degrees of freedom.

**Advantages and limitations.** The three-condition model uses more data to estimate each variance, which gives more stable estimates and more power. But it assumes that the three conditions have the same variance. If one condition is much more variable than the others, the shared variance is too low for the comparisons with that condition and too high for the comparison between the other two. Pairwise models do not make this assumption across all three conditions, but they estimate each variance from fewer runs.

## What our data show

**Observation.**

- *The conditions differ in spread.* Among the {n_complete} proteins measured in all runs, the median standard deviation within a condition is {sd_WT} for WT, {sd_A} for A and {sd_B} for B (Figure 3A). A and B are less than half as variable as WT.
- *The design changes the standard errors in opposite directions.* Compared with the three-condition model, the pairwise model gives standard errors that are, at the median, {ratio_AWT} times as large for A vs WT, {ratio_BWT} for B vs WT and {ratio_AB} for A vs B (Figure 3B).
- *A vs WT and B vs WT depend on the design.* With the common reference, A vs WT has {n_D_AWT} significant proteins in the three-condition model and {n_F_AWT} in the pairwise model, and B vs WT {n_D_BWT} and {n_F_BWT}. A vs B has {n_D_AB} and {n_F_AB}.

![**Figure 3. Spread within conditions and its effect on the standard errors.** (A) For each of the {n_complete} proteins measured in all runs, the standard deviation of its log2 intensity within each condition (common-reference normalisation). (B) For each protein, the standard error of the log2 fold change from the pairwise model divided by that from the three-condition model (common-reference normalisation). Values above 1 mean the pairwise model is less certain. Boxes show the middle half of the proteins; whiskers show the range without outliers.](FIG_model_design){{width=6.5in}}

**Interpretation.** The two designs give almost the same fold changes; they differ in which runs contribute to the variance estimate. In the three-condition model, the low variability of A and B lowers the shared variance, which makes A vs WT and B vs WT more confident than models of those two conditions alone; the pairwise A vs B model leaves out the variable WT runs, which makes A vs B more confident. Pooling is not the only difference: the designs also differ in degrees of freedom, in the variance prior and missing-value model estimated from the data, and in the set of q-values over which each Benjamini–Hochberg adjustment is made. Neither design is necessarily more accurate: the three-condition model is right if the conditions share one variance, the pairwise models if they do not, and with five runs per condition the data cannot settle this.

## What we chose and why

We use the **three-condition model** as the primary analysis and the **pairwise models** as the sensitivity analysis, both on the common reference. The three-condition model is the standard design for an experiment with more than two groups, it matches the Biozentrum's design, and it estimates each variance from all 15 runs. This choice was made after both designs had been seen, and it is not a claim that the three-condition model is more accurate. The A vs WT and B vs WT findings should be read with this in mind: none of them is significant with the pairwise models, and they are reported as candidates.

# 4. Reporting criteria

These criteria are applied after the model. They select and label results; they never change a fold change or a q-value.

## Multiple testing

**Problem.** Each comparison tests about {n_prot_round} proteins. At p < 0.05, about 5% of truly unchanged proteins would be called significant by chance.

**Alternatives.** The Benjamini–Hochberg procedure (Benjamini and Hochberg, 1995) controls the *false discovery rate*: the expected share of false positives among the proteins called significant. A stricter option, such as Bonferroni correction, controls the chance of even one false positive, and has much less power. The adjustment can be done within each comparison, or across all three comparisons together.

**Choice.** Benjamini–Hochberg within each comparison, over all {n_prot} proteins, at q < 0.05. This is the convention in proteomics and in the Biozentrum's analysis. It means that about 5% of the proteins reported in one comparison may be false positives. It does not account for having three comparisons, or for the several analyses that were tried (see the caveats at the start).

## Fold-change threshold

**Problem.** With many proteins, a very small difference can be statistically significant but biologically uninteresting.

**Alternatives.** (a) No threshold (the Biozentrum's analysis). (b) A threshold applied to the estimated fold change after the test (primary analysis: |log2 fold change| ≥ 1, at least twofold). (c) A formal test against a threshold, TREAT (McCarthy and Smyth, 2009). TREAT asks whether the change is *larger* than a given size, rather than different from zero.

**Choice and limitation.** We use (b). It is simple and common. However, the q-value then refers to "different from zero", not to "more than twofold". Option (c) would be stricter, and fewer proteins would pass. The twofold cut-off is a convention, not a biological limit. In our data, the threshold matters mostly for the imputation-based analysis: without it, the Biozentrum's analysis reports {bzq_AWT} instead of {bz_all_AWT} proteins for A vs WT.

## Coverage: well quantified

**Problem.** proDA can call a protein significant even when it was measured in only one or two runs of a condition. Such a result rests on very few values.

**Choice.** We call a significant protein *well quantified* when it was measured in at least {min_runs} of the 5 runs of both compared conditions. Others are reported separately as *few measurements*. This is a label, not a filter applied before the test. The protein stays in the model and in the multiple-testing adjustment, and its q-value is unchanged. The threshold of 3 of 5 (a majority of runs) is a judgement, not a statistical rule. In the primary analysis it moves {few_AWT} of {sig_AWT} (A vs WT), {few_BWT} of {sig_BWT} (B vs WT) and {few_AB} of {sig_AB} (A vs B) significant proteins into *few measurements*.

## Biological exclusions

**Problem.** Some *Plasmodium* protein families vary between parasite clones or with stage composition (for example the proportion of gametocytes), independent of the treatment. A difference in such a protein may not be caused by the condition.

**Choice.** The PI listed {n_rules} protein families or keywords that are not plausible results for this experiment (`input/Potential Genes To Remove Based on Biology.xlsx`). They include variant surface antigens (PfEMP1, rifins, stevors, Pfmc-2TM), exported proteins, invasion and merozoite proteins, gametocyte proteins and other stage-specific proteins. A protein is flagged when its description contains an entry on the list; {n_excluded} of {n_prot} proteins are flagged. Flagged proteins stay in the model and in the tables; they are only marked.

**Limitation.** The list was applied after seeing the results, and it matches on descriptions. It may flag proteins that respond to the treatment, and it misses stage-related proteins with other names. A pattern among the excluded proteins can itself be informative. For example, two excluded gametocyte proteins (P45/48 and male development gene 1) and the sexual stage-specific protein PF3D7_0406200, which is not on the list, are lower in both A and B than in WT, which may point to a difference in gametocyte content.

# 5. Which findings depend on the choices?

Table 2 lists the {n_findings} findings of the primary analysis (well quantified, not biological exclusions; {n_finding_proteins} different proteins) and shows in which of the six analyses each is significant.

Table: **Table 2. Findings of the primary analysis across the six analyses.** A–F as in Table 1; "yes" means significant (q < 0.05 and at least twofold) in that analysis. Fold change and q are from the primary analysis (D).

{table_findings}

**Observation.**

- PF3D7_0401900 (acyl-CoA synthetase, higher in A than in B) is significant in A vs B in all six analyses.
- All other findings (A vs WT and B vs WT) are significant in both limma analyses (A, B) and in none of the pairwise models (E, F).
- {n_dep_norm} findings are not significant with the all-proteins normalisation (C): PF3D7_0316200 in A vs WT and all three B vs WT findings. The other {n_awt_C} A vs WT findings are.
- PF3D7_1479000 (acyl-CoA synthetase, lower in A than in B) is not a finding of the primary analysis ({acs2_fc_cr}, q = {acs2_q_cr}), but it is significant in A vs B in the five other analyses, including the pairwise sensitivity analysis (F).

**Interpretation.** PF3D7_0401900 is the most robust result in the data. The A vs WT and B vs WT findings depend on the three-condition design, and the B vs WT findings also on the normalisation; they are best treated as candidates rather than established differences. PF3D7_1479000 is supported by most analyses but not by the primary one; its status depends on both the normalisation and the design, and it is a candidate, not a result.

# References

Ahlmann-Eltze C, Anders S (2019). proDA: probabilistic dropout analysis for identifying differentially abundant proteins in label-free mass spectrometry. *bioRxiv* 661496. doi:10.1101/661496

Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B* 57(1):289–300. doi:10.1111/j.2517-6161.1995.tb02031.x

Gelman A, Loken E (2014). The statistical crisis in science. *American Scientist* 102(6):460. doi:10.1511/2014.111.460

Lazar C, Gatto L, Ferro M, Bruley C, Burger T (2016). Accounting for the multiple natures of missing values in label-free quantitative proteomics data sets to compare imputation strategies. *Journal of Proteome Research* 15(4):1116–1125. doi:10.1021/acs.jproteome.5b00981

McCarthy DJ, Smyth GK (2009). Testing significance relative to a fold-change threshold is a TREAT. *Bioinformatics* 25(6):765–771. doi:10.1093/bioinformatics/btp053

Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. *Nucleic Acids Research* 43(7):e47. doi:10.1093/nar/gkv007

Smyth GK (2004). Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. *Statistical Applications in Genetics and Molecular Biology* 3:Article 3. doi:10.2202/1544-6115.1027

Välikangas T, Suomi T, Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Briefings in Bioinformatics* 19(1):1–11. doi:10.1093/bib/bbw095

# About this document

Generated by `scripts/build_analytical_choices.py` from `src/ns001/templates/analytical_choices.md`. Every number is calculated from `input/` and `output/statistics/` when the document is built. Software: proDA {proda_version} (R), ProteoFlux 1.10.4 for the Biozentrum's analysis and the limma re-analysis.
