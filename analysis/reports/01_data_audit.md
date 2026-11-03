# Critical assessment - ProteoFlux NS001 (brusatol), WT / A / B

Written for the project scientist and their supervisor, as the decision document for
whether these results can be interpreted biologically yet.

Scope: this is an audit of the **existing** ProteoFlux v1.10.4 output. No statistic was
recomputed, no protein was excluded, and no new differential analysis was run. Every
number below comes from `qc/QC_REPORT.md`, `inventory/DATA_INVENTORY.md` or the CSVs
beside them, produced by the run recorded in `inventory/provenance.yaml`.

**Headline:** the dataset is technically sound at the level of acquisition and
processing, and the two exports are mutually consistent to float round-off. But
missingness is strongly confounded with condition A, it is the dominant axis of
variation in the data, and it is the main driver of the significance lists as they
stand. A large part of each hit list is currently a detection-depth result rather than
an abundance result. Do not interpret the contrast tables biologically in their present
form.

---

## 1. Does the dataset appear technically reliable?

**Confirmed.** At the measurement level, yes, with one bad sample.

- 3582 protein groups, 15 runs, balanced 5/5/5, no runs excluded by ProteoFlux.
- Filtering was applied as configured: identification q <= 0.01, PEP <= 0.05, >= 1
  precursor, contaminants removed. The `qvalue` layer maximum is 0.00937, consistent
  with the stated threshold.
- Normalization works: median-equalisation brings every sample's observed log2 median
  to exactly 17.624 in every sample, so loading differences are corrected on the observed values
  (`fig03`, panel b).
- The workbook and the h5ad agree to <= 8.9e-16 on every statistic and across all 30
  intensity columns once joined on `UNIPROT_AC`.
- 2117 of 3582 protein groups (59.1%) are observed in every replicate of every
  condition. That is a solid quantitative core.
- **Sample 008 (condition A, replicate 3) is an outlier** on every axis: 38.7% missing
  raw intensities against a dataset median of 9.6%, median log2 raw intensity 15.79
  against a dataset median of 17.91, and the most extreme PC1 position. It looks like a low-input or
  partially failed injection.

## 2. Are missing values distributed systematically?

**Confirmed, and this is the central problem.**

- 13.25% of the analysis matrix is imputed. Every missing raw value was filled;
  `X` has no gaps.
- Missingness is **not** balanced across conditions: WT 8.83%, **A 22.11%**, B 8.80%.
  Condition A carries about 2.5x the missingness of the other two.
- It is not driven by sample 008 alone: four of the five A replicates (006, 008, 009,
  010) exceed every WT and B sample.
- **PC1 of ProteoFlux's own embedding, 44.2% of the variance, correlates with
  per-sample missingness at Pearson r = -0.996 (p = 7.2e-15).** The dominant axis of
  this dataset is detection depth. (Correction, phase 2: that embedding comes from
  `layers['centered']`, ProteoFlux's separate QC matrix, not from the imputed analysis
  matrix `X` as stated in the phase-1 figure captions. The correlation is unaffected,
  but the two matrices separate the conditions very differently - see
  `pca_missingness/PCA_MISSINGNESS_REPORT.md`.) PC2 (12.0%) and PC3 (9.2%) are uncorrelated with
  missingness (r = +0.06 and -0.05) and are where biological structure, if present,
  would have to live.
- The apparent condition clustering in the correlation heatmap is largely induced:
  on observed pairs only there is no clean block structure, but on the imputed matrix
  the three conditions separate into blocks (`fig05`). Shared imputed values make
  same-condition samples look alike.
- No protein is detected exclusively in A (0), while 37 are WT-only and 8 B-only.
  A loses proteins; it does not gain them. That is the signature of a detection
  deficit, not of a biological programme that switches proteins on.

## 3. Which samples or conditions require investigation?

1. **Sample 008** - confirm injection amount, digestion and LC performance; decide
   whether it is a technical failure.
2. **Condition A as a whole** - 006, 009 and 010 are also degraded. Establish whether
   brusatol treatment genuinely reduces recoverable proteome depth (a real biological
   or sample-prep effect) or whether the A samples were handled or acquired differently.
   This distinction decides whether A's missingness is signal or artefact, and nothing
   in the data settles it.
3. **Sample 002** - the lowest missingness (3.7%) but the weakest observed-only
   correlation to every other sample; worth a look, though it is a much milder concern.

## 4. How sensitive are the differential results to imputation?

**Confirmed, and the answer is specific: imputation barely moves the fold changes but
badly distorts the variance, and therefore the q-values.**

- Point estimates are robust where both sides are measured. Recomputing each condition
  mean difference on observed cells only shifts the median fold change by 0.00-0.02
  log2 for both the `full` and `weak` tiers.
- For proteins with one entirely unobserved side the observed-only fold change
  **cannot be formed at all**. Their ProteoFlux fold changes - median -4.50 (A_vs_WT),
  -4.13 (B_vs_WT), -3.82 (A_vs_B) - are a property of the `lc_conmed` imputation model,
  not a measurement.
- The variance is where the damage is. Proteins with a fully missing condition have a
  **lower** limma residual variance (median 0.067) than fully observed ones (0.202),
  Mann-Whitney p = 1.3e-42. `lc_conmed` draws an unobserved block from a narrow
  distribution below the detection limit, so those replicates contribute almost no
  within-condition spread. A near-zero denominator follows: `se_raw` reaches 6.1e-16,
  `|t_raw|` reaches 6.7e15, and unmoderated p-values reach 8.8e-185. eBayes moderation
  damps this to a smallest `p_ebayes` of 2.2e-21 but cannot remove it, because the
  variance prior is itself estimated from a feature set that contains these cases.
- The significance gradient is monotone in evidence. In B_vs_WT, 98.9% of proteins with
  an unobserved side are called significant, falling to 0.7% for proteins observed in
  all 5 replicates of both conditions. A result that tracks detection that closely is
  reporting detection.

## 5. Are the ProteoFlux statistics internally consistent?

**Confirmed: yes.** No internal contradiction was found.

- Workbook and h5ad agree to float round-off everywhere tested; all 23 integrity tests
  pass.
- `pilot_study_mode` is False, `pilot_contrasts` is empty, residual df 12 matches a
  15-sample, 3-group design with no batch terms.
- The documented neutralisation rule is applied correctly: the 45 feature x contrast
  cells where **both** sides are entirely missing carry log2FC = 0 and p = q = 1.
- One consequence deserves emphasis rather than correction: this rule fires **only**
  when both sides are empty. A protein seen in 5/5 of one condition and 0/5 of the
  other is not neutralised and receives an ordinary, very small q-value. That is
  ProteoFlux behaving as documented, but it is exactly the case a reader will
  misinterpret.
- Note two naming traps, both documented upstream and both easy to get wrong:
  `Identification Qvalue`/`PEP` are **search-engine identification** confidence, not
  differential significance; and `raw` inside a statistic name (`q_raw`, `se_raw`)
  means **unmoderated**, not raw intensity.

## 6. Which biological comparisons are currently defensible?

Counts below are significant at the exported `q_ebayes` < 0.05, split by how much
measurement sits behind them. `min_observed` is the weaker side of the contrast; note
the workbook's `Observed_<contrast>` column is the **maximum** of the two sides and
would overstate this.

| Contrast | significant | both sides well observed | weaker side 1-2 of 5 | one side 0 of 5 |
|---|---|---|---|---|
| A_vs_WT | 1103 | **637** (57.8%) | 247 | 219 |
| B_vs_WT | 282 | **53** (18.8%) | 143 | 86 |
| A_vs_B | 641 | **271** (42.3%) | 142 | 228 |

- **A_vs_WT is the most defensible**, with the caveat that A's detection deficit is
  confounded with the treatment. Its 637 well-observed hits are corroborated by
  independent spectral counts: only 3 (0.5%) have a fold-change direction that the raw
  precursor counts contradict.
- **A_vs_B is usable on the same footing** - 271 well-observed hits, 3 (1.1%)
  contradicted by spectral counts - but it compares the two treated conditions, so it
  inherits A's depth problem on one side.
- **B_vs_WT is not currently defensible.** Only 53 of 282 hits are well observed, and
  16 of those 53 (30.2%) have spectral counts pointing the opposite way. 81% of the
  list rests on a weak or absent side. Treat B vs WT as hypothesis-generating only.
- Nothing in the `one side 0 of 5` class should be reported as a quantitative fold
  change in any contrast. These proteins may well be genuinely lost - that is a real and
  interesting possibility - but they belong in a separate, explicitly presence/absence
  analysis with its own statistics, not in a fold-change table.

## 7. What to investigate before interpreting

In priority order:

1. **Settle whether A's missingness is biological or technical.** Check input amounts,
   digestion, peptide yields and LC/MS performance logs for 006-010, especially 008.
   Everything downstream depends on this answer.
2. **Decide the role of sample 008** before any reanalysis, and justify the decision in
   writing. Dropping it leaves A with n=4 and changes limma's variance estimate for
   every protein.
3. **Re-run the differential analysis under at least one alternative missing-data
   model** and compare hit lists - for example a presence/absence test for proteins
   with an unobserved side, plus a model fitted without imputation, or a minimum-observations
   filter applied *before* fitting so that BH correction operates on the tested set.
   Do not filter the current q-values post hoc: BH was computed over all 3582 features
   and a filtered subset of it is not a valid FDR.
4. **Test the depth confounder directly** by adding per-sample missingness or median
   intensity as a covariate, and see which of the 637 A_vs_WT hits survive.
5. **Check the 148 single-precursor protein groups** before any of them reach a figure
   (11 are in the A_vs_WT well-observed significant set, 8 in A_vs_B, 2 in B_vs_WT).
6. **Decide how to handle the 146 multi-accession protein groups** before making
   gene-level claims, since their peptides are shared.

---

## Separation of confidence

**Confirmed by the data in hand**
- Balanced 5/5/5 design, no excluded runs, filters applied as configured.
- Workbook and h5ad are mutually consistent; ProteoFlux statistics are internally consistent.
- 13.25% of the analysis matrix is imputed; A carries 22.11% against ~8.8% for WT and B.
- PC1 (44.2% of variance) tracks missingness at r = -0.996.
- Sample 008 is a clear technical outlier.
- Imputation shifts fold changes negligibly where both sides are measured, and lowers
  residual variance roughly threefold where a condition is unobserved.
- Significance rate falls monotonically with observed evidence in all three contrasts.

**Possible concerns, not yet established**
- Whether A's depth deficit is treatment biology or sample handling. The two are
  indistinguishable in this dataset.
- Whether the condition blocks in the imputed correlation matrix reflect any real
  biological grouping once depth is accounted for.
- Whether B_vs_WT contains any true signal at all; its best-supported hits are the ones
  most often contradicted by spectral counts.
- Whether median-equalisation is the right normalisation when detection depth differs
  this much between conditions.

**Hypotheses worth testing, stated as hypotheses**
- Brusatol treatment (condition A) genuinely reduces recoverable proteome depth, in
  which case the 219 A_vs_WT proteins with no observed A value are real losses and
  should be analysed as presence/absence rather than as ~-4.5 log2 fold changes.
- The well-observed A_vs_WT and A_vs_B hits (637 and 271, largely spectral-count
  corroborated) carry the genuine abundance signal in this experiment.
- B is a mild or near-null perturbation at the proteome level, and its 282 hits are
  mostly a missingness artefact.
