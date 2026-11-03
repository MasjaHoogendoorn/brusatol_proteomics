# Phase 2 critical assessment - what the WT / A / B separation actually is

Written for the project scientist and their supervisor, as the decision document for
which differential analysis to run next.

Scope: diagnostics on the existing ProteoFlux v1.10.4 output. No differential statistic
was recomputed, no protein was excluded from any table, and sample 008 was removed from
no input - it is held out only in labelled sensitivity rows. Every number below comes
from `PCA_MISSINGNESS_REPORT.md` or the CSVs beside it.

**Headline:** the clustering of WT, A and B that the analysis matrix shows is produced
almost entirely by cells that were never measured. Among proteins that were actually
measured in every run, the conditions barely separate, the separation that remains
disappears when one run is held out, and the dominant axis of the data is detection
depth rather than condition. A separate and independent problem compounds this: median
normalisation over each run's own observed set biases condition A downward on every
protein. Neither finding shows that nothing happened biologically - they show that the
current statistics cannot tell us whether anything did.

---

## 1. Does condition A still separate when imputed values are removed?

**Barely, and not robustly.** This is a verified finding.

| Matrix | Proteins | Silhouette | pseudo-F | p |
|---|---|---|---|---|
| Analysis matrix `X` (lc_conmed imputed) | 3582 | **0.82** | 160 | 0.0001 |
| ProteoFlux QC matrix `centered` | 3582 | 0.06 | 4.5 | 0.0064 |
| Complete case, no imputation | 2117 | **0.07** | 3.5 | 0.0059 |

Silhouette on PC1-2 falls from 0.82 to 0.07 when imputed values are taken away. The
conditions remain statistically distinguishable by permutation (p = 0.006), but the
effect is small and nothing like the clean three-cluster picture the imputed matrix
produces.

Splitting the analysis matrix by whether a protein contains any imputed cell is
decisive:

| Subset of `X` | Proteins | Silhouette | pseudo-F |
|---|---|---|---|
| no imputed cell | 2117 | 0.07 | 3.5 |
| at least one imputed cell | 1465 | **0.93** | 926 |
| sparse complement (<4/5 somewhere) | 1010 | **0.95** | 1609 |

**The clustering is a property of the imputed cells, not of the measured abundances.**

Note what complete-case filtering costs: it discards 1465 of 3582 protein groups
(40.9%), and those are the low-abundance and condition-specific ones - exactly where a
real treatment response could live. Surviving complete-case filtering is therefore
*not* evidence that a separation is biological, and failing to survive it is not
evidence that a protein is unchanged. Both directions of that inference are invalid.

## 2. How much does the PCA depend on protein selection?

**Almost entirely on selection; almost not at all on imputation method.** Verified.

On one fixed subset of 2572 proteins with at least 4 of 5 observations in every
condition - only 1.39% of cells missing - four different missing-value treatments are
interchangeable:

| Treatment | Silhouette | pseudo-F |
|---|---|---|
| lc_conmed (ProteoFlux) | 0.097 | 3.9 |
| feature mean, condition-blind | 0.092 | 3.7 |
| condition median (MAR) | 0.097 | 3.9 |
| left-censored at the 1% quantile (MNAR) | 0.045 | 3.6 |

The spread across methods (0.045-0.097) is trivial next to the spread across protein
subsets (0.07 to 0.95). Note too that `lc_conmed` on this subset gives silhouette 0.097,
not the 0.82 it gives on the full matrix: **the algorithm is not the problem, the
sparsity of what it is asked to fill is.** Changing the imputation method alone will not
change the conclusions.

## 3. Is sample 008 driving the separation?

**It drives the observed-data signal but not the imputed one.** Verified, with the
protein set held fixed so that only the sample changes.

| Analysis (2117 complete-case proteins throughout) | r(PC1, missingness) | pseudo-F | p |
|---|---|---|---|
| all 15 runs | -0.984 | 3.53 | 0.0059 |
| 008 held out | -0.401 | 1.14 | **0.379** |

With 008 held out there is **no statistically detectable condition separation in the
measured data at all**. In the imputed matrix, by contrast, holding out 008 changes
essentially nothing (silhouette 0.82 to 0.84). So the little real signal there is rests
on one run, and the large apparent signal does not need that run because it is
manufactured elsewhere.

This comparison must hold the protein set fixed. Dropping 008 and recomputing the
complete-case set gives 2462 proteins, which changes the samples and the proteins at the
same time and is not interpretable; that row is reported separately in the full table.

008 remains in every input and every table.

## 4. Do the observations support intensity-dependent missingness?

**Yes, strongly - and that is only part of the story.** Verified.

Spearman rho between a protein's mean observed intensity and the number of runs in which
it is missing is **-0.794**. Proteins seen everywhere sit at 18.70 log2; those missing in
13 runs sit at 13.01. This is textbook left-censored (MNAR) dropout, and it means
missing values must not be treated as absence.

But abundance alone does not explain condition A. Scoring detection against abundance
estimated from WT only, so that a protein's bin does not depend on detection in the
condition being scored:

| WT abundance decile | WT detected | A detected | B detected |
|---|---|---|---|
| lowest | 60.6% | **22.6%** | 55.5% |
| 2nd | 79.3% | **43.9%** | 78.3% |
| 3rd | 87.8% | **62.5%** | 90.4% |
| 6th | 98.7% | 94.2% | 98.5% |
| highest | 100% | 100% | 100% |

**B tracks WT almost exactly at every level; A falls 38, 35 and 25 percentage points
below WT in the three lowest deciles, stays below it until the eighth, and converges
only among the most abundant proteins.** A's extra missingness is therefore not a
consequence of its proteins being intrinsically less abundant.

This is an association, not a mechanism. Two explanations fit this table equally well
and the data cannot separate them:

- a sensitivity or loading deficit in the A runs (less material, worse chromatography,
  lower ion current), or
- a genuine global reduction in protein abundance in A, which median normalisation
  removes from the intensities while leaving its footprint in the detection rate.

Brusatol is reported as a translation inhibitor, so the second is biologically
plausible, not a strawman. Nothing in this dataset decides between them.

## 5. Is there evidence of systematic technical variation?

**Yes, on two counts.** Both verified.

*Depth gradient.* Complete-case PC1 (44.1% of variance) correlates with proteins
quantified at r = +0.984, total spectral counts +0.941, median raw intensity +0.922 -
even though these 2117 proteins have no missing values. Condition shows a weak effect
only on that same axis (ANOVA p = 0.012); PC2 and PC3, carrying a further 41% of the
variance, show none (p = 0.48 and p = 0.86). **There is no condition axis independent of
sample depth.**

*A normalisation artefact specific to condition A.* ProteoFlux equalises each run's
median over that run's **own observed proteins**. Because runs differ in which proteins
they detect, the reference set is itself a function of missingness. For every WT and B
run the own-observed median sits 1.09-1.35 log2 below the median over the shared 2117
proteins; in A that gap is compressed to 0.88 (009), 0.61 (010) and just 0.11 (008),
because their low-abundance tails are absent. Forcing those medians to be equal pushes
the high-missingness runs down. The consequence, on the 2117 proteins measured in every
run:

| Contrast | As ProteoFlux normalised | Re-normalised on the shared set |
|---|---|---|
| A - WT | **-0.384** | **+0.081** |
| B - WT | +0.090 | +0.040 |
| A - B | **-0.494** | **+0.021** |

**A's apparent global downregulation on fully measured proteins reverses when every run
is equalised over the same protein set.** B, which has no missingness excess, barely
moves. A substantial part of every A fold change in the current results is therefore a
normalisation artefact rather than a measurement.

The re-normalisation is a diagnostic, not a correction. It assumes the shared 2117
proteins are not themselves systematically shifted by treatment - the standard
assumption, and an untested one. If brusatol really does reduce global protein
abundance, then equalising medians over *any* protein set removes the very effect of
interest, and no normalisation of this dataset alone can recover it.

## 6. Which biological interpretations remain plausible?

Separating what is established from what is merely consistent with the data:

**Verified**
- Detection in A is substantially worse than in WT and B at matched abundance.
- No protein group is detected exclusively in A (0), against 37 WT-only and 8 B-only.
  A loses proteins; it does not gain them.
- Among proteins measured in all 15 runs, conditions barely separate, and not at all
  once 008 is held out.
- The direction and size of A's fold changes depend strongly on the normalisation
  reference set.

**Statistical associations, cause unresolved**
- A's depth deficit co-varies with condition, so every A contrast is confounded with it.
- Significance is concentrated among sparsely measured proteins in all three contrasts
  (section 7 below).
- Complete-case PC1 is a quality axis that also weakly separates conditions; the two
  cannot be told apart in these data.

**Biological hypotheses that remain live**
- Brusatol reduces global protein abundance or proteome complexity in A, with the
  detection deficit as its real footprint. Consistent with everything above, and
  currently indistinguishable from a technical deficit.
- A subset of genuinely regulated proteins exists within the well-measured core. The
  phase-1 audit found 637 A vs WT hits with both sides well observed, of which only 3
  (0.5%) are contradicted by spectral counts - but section 5 shows their magnitudes and
  possibly their signs are affected by the normalisation bias, so they need re-deriving
  before being believed.
- B is a weak or near-null perturbation at the proteome level. Supported by B tracking
  WT at every abundance level, by B - WT being the smallest shift under either
  normalisation, and by the phase-1 finding that only 53 of its 282 hits are well
  measured.

## 7. What cannot be distinguished without more information?

These are not resolvable by further analysis of this file:

1. **Technical deficit versus genuine global abundance loss in A.** Needs total protein
   input per run, digestion and peptide yields, LC/MS performance logs (total ion
   current, base-peak intensity), or - decisively - a spike-in standard or a total-protein
   readout external to the MS run.
2. **Whether run 008 is a failed injection or a real sample.** Needs the same records.
   Everything that remains of the measured-data condition effect depends on this.
3. **Whether the shared protein set is itself treatment-shifted**, which determines
   whether median normalisation is valid here at all. Needs a spike-in or an orthogonal
   quantification.
4. **Whether proteins never detected in A are absent or merely below the detection
   limit.** Needs targeted measurement (PRM/MRM) or a western blot on a handful of
   candidates.
5. **Whether the A runs differ in acquisition order or batch.** `obs` carries only
   CONDITION and REPLICATE, and ProteoFlux recorded no batch factor, so run order is
   simply unavailable here.

PCA establishes none of this. It describes which samples resemble which; it does not
identify a cause, and no arrangement of these points can.

---

# Recommendation for the next analysis

Evaluating the four options as posed:

**A. Retain the original ProteoFlux analysis — no.** Its significance is concentrated in
sparsely measured proteins in all three contrasts: significant proteins have a higher
imputed fraction (p <= 4e-103), lower residual variance (p <= 2e-38) and fewer precursors
(p <= 3e-37) than non-significant ones. For B vs WT the median significant protein has
73% of its values imputed and 3 precursors. On top of that, every A fold change carries
the normalisation bias of section 5. The result set cannot be interpreted as it stands.

**B. Re-run with a more conservative `lc_conmed` — not on its own.** Section 2 shows the
imputation method is not what drives the structure; four very different treatments gave
indistinguishable results on a well-covered subset. Tuning `lc_conmed` would change the
numbers without addressing either real problem.

**C. proDA on the normalised pre-imputation values — yes, this is the main step.** proDA
models left-censored dropout explicitly rather than inventing values, propagates the
resulting uncertainty into the standard error, and therefore does not manufacture the
near-zero residual variances that produce the current q-values. It is the right tool for
exactly the failure mode diagnosed here.

**D. A full multi-method sensitivity analysis — more than is needed now.**

**Recommended: C, with two specific conditions attached, and a reduced form of D.**

1. **Fix the normalisation first.** Re-normalise on a set of proteins observed in all
   runs (or use a median-of-ratios / robust method on that set) before any model is
   fitted. Without this, every A contrast inherits a ~0.4 log2 bias and C will simply
   produce better-calibrated versions of biased estimates. This is the single highest-value
   change and it is cheap.
2. **Run proDA on the re-normalised pre-imputation matrix**, reporting for every protein
   the number of observations per condition alongside the estimate, and keeping the
   presence/absence cases as a separate, explicitly labelled result rather than as fold
   changes.
3. **One sensitivity axis only, not four:** repeat with 008 held out. That is the single
   comparison the diagnostics show actually changes the answer. Report both.

Everything else - alternative imputation methods, conservative `lc_conmed`,
multi-method comparison - can wait until the data question in section 7 is answered,
because none of it can resolve the confound.

**Before any of that, request the run metadata** (protein input per run, peptide yields,
LC/MS performance logs, acquisition order). It costs nothing, it is the only thing that
can separate the two live explanations, and it determines how the proDA output should be
read. A re-analysis delivered before that information arrives will be statistically
sound and still uninterpretable.
