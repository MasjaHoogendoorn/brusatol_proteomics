# Phase 3 - what survives a missing-aware reanalysis

Written for the project scientist, their supervisor and the experimental malaria group,
as the decision document for what may be reported and what must be followed up.

Scope: an independent differential analysis with Bioconductor **proDA 1.24.0** (R 4.5.3),
run four ways - two normalisations crossed with sample 008 in and out - plus a
leave-one-sample-out influence pass. The original ProteoFlux results are preserved
untouched and are compared against, never overwritten. Every number below comes from
`PRODA_REPORT.md`, `NORMALISATION.md` or the CSVs beside them.

**Headline.** The number of differentially abundant proteins this experiment can support
is roughly ten per contrast, not several hundred. That is not because proDA is strict: on
the 2117 proteins measured in every run, where no model has to handle a single missing
value, an ordinary two-sample t-test finds **zero** significant proteins for A vs WT and
proDA finds three, while ProteoFlux reports 408. The experiment is also underpowered for
the effects it contains. A small, consistent set of large decreases in condition A does
survive everything we threw at it, and those are worth following up.

---

## 1. How much do the estimated effects depend on normalisation?

**For a protein measured in every run, not at all in rank and entirely in offset.**

The two normalisations differ by an *exact* constant for the 2117 completely observed
proteins (sd of the difference 4e-07). The constant is large: +0.465 log2 for A vs WT and
+0.516 for A vs B, against only -0.051 for B vs WT. Rank order is essentially untouched
(Spearman 0.92-0.999 on condition-mean fold changes; Pearson 0.976-0.997 on the proDA
estimates), but because the shift is large relative to typical effect sizes, only **68%**
of A vs WT and **61%** of A vs B proDA estimates keep their sign, against **93%** for
B vs WT.

So normalisation does not reshuffle the proteome; it slides the A contrasts bodily up or
down. Which of the two is right is **not identifiable from these data**:

- Strategy A (ProteoFlux) assumes each run's own observed set is an unbiased reference.
  That assumption is violated here, demonstrably: the A runs detect a truncated
  low-abundance tail, so their own-observed median is not comparable to WT's.
- Strategy B assumes the 2117 shared proteins are not systematically shifted by
  treatment. If brusatol really does reduce protein abundance broadly, that assumption is
  false and Strategy B erases the effect of interest.

Both cannot be right, and nothing in the file decides between them. **This is the single
largest source of uncertainty in the A contrasts, larger than the choice of statistical
model.** For proteins with missing values the shift is no longer constant (sd up to 0.13),
because their condition means average over different subsets of runs - so normalisation
and missingness are not separable concerns.

## 2. Does proDA support the original major findings?

**No - it supports about 1% of them, and the discrepancy is not confined to imputed
proteins.**

| Contrast | ProteoFlux | proDA normA, 15 | proDA normA, no 008 | proDA normB, 15 | proDA normB, no 008 |
|---|---|---|---|---|---|
| A vs WT | 1103 | 18 | 12 | 14 | 1 |
| B vs WT | 282 | 2 | 6 | 18 | 10 |
| A vs B | 641 | 8 | 6 | 10 | 6 |

Counts alone prove nothing, so the obvious objection - that proDA is simply conservative -
was tested directly. Restrict to the **2117 proteins observed in all 15 runs**. There,
ProteoFlux imputed nothing, proDA had nothing to censor, and an ordinary two-sample
t-test sees exactly the same numbers:

BH is re-applied over those same 2117 proteins for both methods, so the testing universe
is matched:

| Contrast | t-test, BH | proDA, BH | ProteoFlux | t-test median SE | proDA median SE |
|---|---|---|---|---|---|
| A vs WT | 0 | 3 | 408 | 0.325 | 0.286 |
| B vs WT | 0 | 0 | 8 | 0.269 | 0.286 |
| A vs B | 2 | 2 | 174 | 0.237 | 0.286 |

proDA is in line with the simplest possible test - marginally more powerful for A vs WT,
identical elsewhere - and their standard errors agree to within 0.04 log2. **ProteoFlux's excess is present where no value
was ever imputed.** The mechanism was identified in the phase-1 audit: its eBayes variance
prior is pooled across all 3582 features, including those whose within-condition variance
collapsed because a whole condition was filled from a narrow distribution (median residual
variance 0.067 against 0.202 for fully observed proteins). A prior dragged down by those
features shrinks every protein's variance and inflates every t statistic.

Where the two methods disagree most is exactly where one side was never measured. Overall
correlation between ProteoFlux and proDA fold changes is only r = 0.39 for A vs WT, but
that is driven by the proteins with an unobserved side, which ProteoFlux places at -5 to
-9 log2 and proDA places near zero.

## 3. Which proteins remain stable?

Using significance in at least 3 of the 4 proDA analyses as the bar:

| Contrast | robust proteins | weaker side observed | \|log2FC\| range |
|---|---|---|---|
| A vs WT | **10** | 4-5 of 5 | 1.70 - 2.48 |
| A vs B | 7 | 1-5 of 5 | 2.17 - 6.18 |
| B vs WT | 6 | 1-5 of 5 | 1.25 - 5.72 |

The A vs WT set is the strongest: all ten are measured in at least 4 of 5 runs on both
sides, carry 7-23 precursors, and are **decreases** of 3.3- to 5.6-fold. ProteoFlux agrees
with proDA on their effect sizes to within about 0.1 log2 - the two methods never disagreed
about these proteins, only about the hundreds of others. One protein group
(`Q8IIX5` / PF3D7_1102500, log2FC -2.40, 5/5 observed, 23 precursors) is significant in all
four analyses.

Across the whole table, 1429 of 3582 A vs WT proteins are labelled `stable effect estimate`
and 2978 of 3582 for B vs WT. Stability here means the estimate barely moves across the
four analyses; it does **not** mean the protein is biologically validated, and most stable
proteins have effects indistinguishable from zero.

## 4. Are method disagreements associated with missingness?

**Yes, strongly, and that was the prediction going in.** Agreement between ProteoFlux and
proDA is close for proteins measured on both sides and collapses where one condition was
never observed; the `method_comparison.csv` table splits every comparison by coverage.
Of 1103 ProteoFlux A vs WT hits, 18 are also significant under proDA with the same
normalisation and the same runs, and 10 survive in at least three proDA analyses.

The 1144 proteins labelled `direction-unstable` for A vs WT deserve a specific caveat
against over-reading: their median |log2FC| is 0.26, **none** exceeds 1.0, and none is
significant anywhere. Their signs flip because their true effects are near zero, not
because the methods contradict each other.

## 5. Is sample 008 unusually influential?

**Under proDA, no - and this revises the phase-2 conclusion.**

Refitting with each run held out in turn and measuring the median absolute change in
log2FC, 008 ranks **2nd of 15**, behind **002, a WT run**:

| Rank | Run | Condition | Mean influence (log2) |
|---|---|---|---|
| 1 | 002 | WT | 0.104 |
| 2 | 008 | A | 0.089 |
| 3 | 007 | A | 0.079 |
| 4 | 001 | WT | 0.077 |
| ... | | | down to 0.022 |

For A vs WT specifically, dropping 008 shifts estimates by a median 0.133 log2, which is
*less* than dropping 002 shifts B vs WT (0.156). Fold changes stay highly correlated with
the full fit in every case.

Phase 2 found 008 dominant in a PCA of complete-case data; that is not contradicted. The
difference is that PCA of a complete-case matrix is driven by overall sample position,
whereas proDA estimates each protein's effect with the dropout mechanism modelled
explicitly, which is precisely 008's pathology. **008 should not be excluded.** The
`normB, no 008` analysis dropping to a single significant protein for A vs WT reflects
lost power from n = 4, compounded by Strategy B's shift, rather than removal of an
artefact.

## 6. Are the A vs WT conclusions still supported?

**A short list is; the published list is not.** Ten proteins survive, all large decreases
in well-measured proteins. The claim that ~1100 proteins change between A and WT is not
supported by any missing-aware model, nor by a plain t-test on the subset where no
imputation was involved.

Two caveats attach even to the ten. First, their magnitude depends on normalisation
(+0.465 log2 systematic shift), so "3.2-fold down" could be "2.3-fold down" under
Strategy B - the direction survives, the size is uncertain. Second, condition A's
detection deficit remains confounded with condition, so a global component cannot be ruled
in or out.

## 7. Are the B vs WT conclusions more reliable?

**They are better behaved but weaker, and they are the most normalisation-stable result
in the dataset.** B vs WT barely moves between normalisations (-0.051 log2 shift, 93% sign
agreement, 2978 of 3582 proteins labelled stable), because B has no missingness excess.
That is a real methodological advantage.

But reliability is not the same as signal. On completely observed proteins both the t-test
and proDA find **zero** significant B vs WT proteins; the median |log2FC| there is 0.16.
Six proteins reach significance in at least three analyses, and their weaker side goes down
to 1 of 5 observations. The honest reading is that **B is a weak or near-null perturbation
at the proteome level**, which is a result, and that the 282 ProteoFlux hits were largely a
missingness artefact - consistent with the phase-1 finding that only 53 of them were well
measured.

## 8. Can we separate global biological depletion from technical sensitivity?

**No. This remains unidentifiable, and this analysis was not able to change that.**

- **Hypothesis A - real proteome change in A, possibly including broad decreases.** Fits:
  the ten robust decreases; no protein detected exclusively in A; the detection deficit at
  matched abundance.
- **Hypothesis B - reduced quantitative sensitivity in A.** Fits equally: the same
  detection deficit; the truncated low-abundance tail; the large normalisation offsets for
  the A runs.
- **Both at once** is entirely plausible and is what we would expect if a translation
  inhibitor reduced material *and* the lower-input samples then performed worse.

Every normalisation in routine use, including both tested here, forces a common centre
across samples and therefore **removes any global component by construction**. No
reanalysis of this matrix can recover an absolute scale. What is identifiable is *relative*
change: which proteins move differently from the bulk. The ten A vs WT proteins are
statements of that kind and should be described that way.

**This must be said plainly in any write-up: these are relative abundance changes within a
normalised proteome. They are not measurements of total protein production per parasite,
and nothing here licenses that claim.**

## 9. What deserves experimental follow-up?

1. **The ten robust A vs WT decreases**, led by PF3D7_1102500. Well measured, large,
   method-independent, spectral-count corroborated. Targeted validation (PRM or western)
   on three or four of these is the cheapest way to convert a statistical result into a
   biological one.
2. **An orthogonal measure of total protein per parasite** under A - BCA on matched
   parasite counts, a spike-in standard, or total ion current with recorded input. This is
   the only way to separate Hypotheses A and B, and it decides how every A fold change
   should be read.
3. **Presence/absence candidates**, handled separately from fold changes: the 225 proteins
   never detected in A. They may be genuinely lost, and PRM would settle it, but they must
   not be reported with the -4.5 log2 fold changes the imputation produced.
4. **More replicates, if A vs WT is the central claim.** At 5 vs 5 with a median SE near
   0.3 log2, BH over 3582 tests needs roughly a 3-fold change to reach significance, while
   the median well-measured effect is 1.3-fold. Doubling replicates is worth more than any
   further reanalysis.

---

# Final summary

## A. What changed compared with the original ProteoFlux analysis?

The number of differentially abundant proteins fell by about 98%: 1103 to 18 for A vs WT,
282 to 2 for B vs WT, 641 to 8 for A vs B under matched normalisation and samples. Fold
changes for well-measured proteins are essentially unchanged - the two methods agree to
about 0.1 log2 on the proteins that survive. What changed is the uncertainty attached to
them, and the treatment of proteins with an unobserved condition: ProteoFlux assigned those
fold changes of -4 to -9 log2 with q-values down to 1e-18, where proDA places them near
zero with wide intervals.

## B. Which conclusions are reasonably stable?

- Ten protein groups decrease in A relative to WT by 3.3- to 5.6-fold; all measured in at
  least 4 of 5 runs on both sides, significant in at least 3 of 4 analyses, and agreed on
  by both statistical methods.
- B is at most a weak perturbation of the proteome relative to WT.
- Condition A detects fewer proteins than WT and B at matched abundance.
- ProteoFlux's significance was inflated by a variance prior contaminated by
  imputation-flattened features; the inflation reaches proteins that were never imputed.

## C. What is sensitive to normalisation, missingness or sample 008?

- **Normalisation:** the size, and for a third of proteins the sign, of every A fold
  change. B vs WT is nearly immune.
- **Missingness:** essentially all of the difference between ProteoFlux and proDA; the
  entire `imputation_only` class; and the protein-specific part of the normalisation shift.
- **Sample 008:** less than phase 2 suggested. Under proDA it is the 2nd most influential
  run of 15, behind a WT run. It should stay in.

## D. What remains fundamentally uncertain?

Whether condition A's deficit is biological, technical, or both. No normalisation of this
dataset can answer it, because all of them remove the global component by construction.
Also uncertain: whether proteins never detected in A are absent or merely below the
detection limit, and whether the 2117 shared proteins used as the Strategy B reference are
themselves treatment-shifted.

## E. The single most informative next step

**Obtain an orthogonal, non-MS measure of total protein per parasite for condition A** -
BCA or equivalent on matched parasite counts, ideally with a spike-in standard in future
runs. It is cheap, it is the only thing that distinguishes the two live hypotheses, and it
determines whether the ten robust decreases should be read as specific depletion against an
unchanged background or as the sharpest part of a global reduction. Until it exists,
further statistical work on this matrix cannot add information.

---

### For the experimental group, in plain terms

We re-analysed the proteomics with a method that, instead of guessing values for proteins
it could not see, treats "not detected" as genuinely unknown and widens the error bars
accordingly. Almost all of the original hit list disappeared. That is not the new method
being fussy: on the ~2100 proteins measured in every single sample, even a basic
statistical test finds nothing significant for A versus WT, so the original count was too
high regardless of how missing values are handled.

What does survive is a short list of ten proteins that drop roughly 3- to 6-fold in
condition A. These are measured in nearly every replicate, both methods agree on them, and
they are the right targets for a confirmation experiment.

Two cautions. First, condition A detects fewer proteins overall, and we cannot tell from
these data whether the parasites genuinely made less protein or whether those samples
simply ran less well; that changes how the fold changes should be read, so it is worth
measuring protein input directly. Second, all of these numbers are *relative* - how a
protein changed compared with the rest of the proteome. They are not a measure of how much
protein a parasite made in total, and should not be described that way.
