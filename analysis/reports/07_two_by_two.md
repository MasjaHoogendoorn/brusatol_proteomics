# Normalisation reference x inference method: a controlled 2 x 2

Stages `07_two_by_two.py` (fits) and `07b_two_by_two_compare.py` (comparison).
Tables in `results/two_by_two/`, figures T1-T3. Every number here is recomputed
from `layers['raw']`; no original result was modified.

| | lc_conmed + limma/eBayes | proDA |
|---|---|---|
| `median_equalization` | **A** Biozentrum baseline | **C** |
| `median_equalization_intersection` | **B** | **D** |

All four use the same 3582 protein groups, the same 15 runs (WT/A/B, 5 each),
the same three contrasts in the same direction, and the same protein and sample
order. Nothing is filtered anywhere: the >=3/5 coverage classes below are an
annotation on the output, never an input.

---

## 0 Controls

The 2 x 2 is only interpretable if the cells differ in one thing at a time.

- **A still is the delivered analysis.** Rebuilt from `layers['raw']` it
  reproduces ProteoFlux's statistics to max |ΔlogFC| = 1.4e-6 and max |Δq| =
  5.9e-6, with identical significant sets: **1103 / 282 / 641** for
  A vs WT / B vs WT / A vs B.
- **The common reference is the complete-case set**: **2117** of 3582 proteins
  are measured in all 15 runs, confirming the figure assumed earlier.
- **`median_equalization_intersection` is native to ProteoFlux v1.10.4**
  (`preprocessing.py`; it is in `LOG2_NORMALIZATION_METHODS`). Its arithmetic is
  transcribed, not approximated, and a test re-derives it independently in
  pandas. Note its reference level is the median of the complete block, not of
  all observed cells, so its offsets are not a shifted copy of the originals.
- **A and C were given the same matrix, B and D the same matrix**, asserted by
  SHA-256 of the float64 bytes and by reading the TSVs handed to R back in.
  Missing values survive both normalisations: 7117 NA cells before and after.
- **Both normalisations are applied to all 3582 proteins.** The complete-case
  set only estimates the offsets; nothing is discarded for not helping estimate
  them.

Software: ProteoFlux 1.10.4 (pinned checkout, tag v1.10.4 / `7853d7d`),
inmoose limma, proDA 1.24.0 on R 4.5.3, seed 42 for `lc_conmed`, seed 1 inside
`proda_fit.R`.

---

## 1 The four results

q < 0.05, all 3582 proteins tested in every cell:

| contrast | A | B | C | D |
|---|---|---|---|---|
| A vs WT | **1103** | 572 | 18 | 14 |
| B vs WT | 282 | 292 | 2 | 18 |
| A vs B | 641 | 385 | 8 | 10 |

With |log2FC| >= 1 additionally required: A 618 / 213 / 393, B 390 / 219 / 303,
C 18 / 2 / 8, D 13 / 18 / 10. Restricting to proteins estimable in all four
changes none of these counts, so the differences are differences in estimates
and not in the tested universe. proDA returns an estimate for every protein;
limma neutralises 8 (A vs WT) and 37 (A vs B) feature x contrast cells where
both sides are entirely missing.

**The axis that matters is the model, not the normalisation.** Changing the
normalisation moves counts by a factor of about two; changing the model moves
them by a factor of 20 to 140.

---

## 2 Normalisation (A vs B)

**Offsets.** The common reference raises condition A's offsets and lowers WT's
and B's:

| condition | mean offset, original | mean offset, common reference | mean change |
|---|---|---|---|
| WT | +0.013 | −0.060 | **−0.073** |
| A | +0.566 | +0.958 | **+0.392** |
| B | −0.410 | −0.533 | **−0.124** |

The change is systematic within each condition and largest for A, whose runs
move by +0.16 to **+1.04** log2 (run 008). This is the expected consequence of
removing a detection-dependent reference: A detects fewest proteins, so its
all-observed median sits on a different part of the distribution than WT's.

**Fold changes.**

| contrast | median shift (B − A) | sd | proteins moving > 0.1 | sign changes |
|---|---|---|---|---|
| A vs WT | **+0.465** | 0.167 | 3215 of 3582 | 1116 |
| B vs WT | −0.051 | 0.025 | 36 of 3582 | 233 |
| A vs B | **+0.516** | 0.175 | 3121 of 3582 | 1379 |

1. The normalisation factors change substantially, and **only for A**.
2. Yes, the shift is far larger for condition A.
3. Fold changes move systematically in one direction, by about half a log2 unit
   for any contrast involving A.
4. 1116 proteins change the sign of their A vs WT estimate - about 31%. Most sit
   near zero, where a 0.46 shift crosses the origin.
5. The shift depends on coverage, but **the opposite way round from intuition**:
   median |Δ| is 0.465 for proteins measured at least 3/5 in both conditions and
   only 0.056 for proteins absent from one. Imputed values follow the shifted
   detection limit, so they move with it and the difference largely cancels.
   The correlation of |Δ| with the lower observed count is 0.90.

**Does this support the original normalisation's assumptions?** It does not
settle it. The original estimates each run's offset from whatever that run
detected, which makes the reference depend on detection depth; the common
reference removes that dependence but assumes the 2117 always-detected proteins
are not themselves systematically shifted by treatment. Both are assumptions
about the same unmeasured quantity. **B vs WT is nearly invariant to the choice
(median shift 0.05), so conclusions about B vs WT do not rest on it; everything
involving A does.**

---

## 3 Missingness and model (A vs C, B vs D)

Split by the measurement evidence for the contrast being tested, counted on
`layers['raw']`, for A vs WT:

| evidence | n | median \|Δlog2FC\|, A vs C | Pearson r |
|---|---|---|---|
| both >= 3/5 | 2813 | **0.0066** | 0.995 |
| 1-2/5 in one | 542 | 0.129 | 0.874 |
| 0/5 in one | 227 | **4.37** | 0.859 |

B vs D gives the same picture (0.0030 / 0.115 / 4.78).

**For well-measured proteins the two models agree almost exactly** - a median
disagreement of 0.007 log2 is far below the measurement noise. **They disagree
by several log2 units for proteins absent from one condition**, where
`lc_conmed` supplies a value near the detection limit and proDA instead widens
the uncertainty rather than inventing a location. So yes: extreme fold changes
are a property of missing-value handling, not of the measurements.

**Significance.** Of A's 1103 A vs WT hits, 637 are well measured, 247 rest on
1-2 observations in one condition and 219 on none. Across the three contrasts,
**42% to 89% of each limma hit list rests on proteins measured at most twice in
one condition** (T3). proDA finds 18, of which 17 are well measured.

**Every proDA hit is also a limma hit** - in all six contrast x normalisation
combinations the overlap equals the proDA count exactly. proDA's results are a
strict subset of limma's, not a competing list. The disagreement is entirely
about what limma adds.

That one model reports fewer proteins is not evidence it is right. proDA assumes
a particular dropout curve and shrinks accordingly; where a protein really is
absent from a condition, proDA will understate the effect and limma will
describe it with a number the data cannot pin down. Both failure modes are
live here.

---

## 4 Robustness

**16 protein x contrast results** (15 distinct proteins) are significant at
q < 0.05 in **all four** analyses, with the same direction and |log2FC| >= 1
everywhere, and pass contrast-specific >=3/5 coverage: 10 in A vs WT, 5 in
A vs B, 1 in B vs WT. All ten A vs WT results are **decreases in A**, with
|log2FC| between 1.4 and 2.6 under every analysis. Nine of the sixteen are on
the PI's biological exclusion list, which is metadata here and removed nothing.

- **Robust across all four:** those 16, listed in `robust_proteins.csv`.
- **Depends strongly on normalisation:** every A vs WT and A vs B effect size,
  which moves by about 0.46 log2, and the 1116 proteins whose sign flips.
- **Depends strongly on the model:** the 466 of 1103 A vs WT hits that rest on
  sparse observation, and all 219 that rest on none.
- **Lacks direct measurement evidence:** the 0/5-in-one class, 227 proteins for
  A vs WT. These have a fold change in A and B only because something was
  imputed.

---

## 5 Limitations

**No normalisation can be established as correct from these data.** Every
method here removes a per-sample location term by construction. The original
estimates it from each run's own detected set; the common reference estimates it
from proteins detected everywhere. Deciding between them requires knowing
whether total protein per parasite differs between conditions, which no
reanalysis of this matrix can supply.

**Biological versus technical remains open.** Condition A detects fewer
proteins and sits lower after normalisation. That is equally consistent with
less protein per parasite and with a loading or injection difference. The
normalisation experiment makes the stake explicit: the answer moves A vs WT
fold changes by about half a log2 unit, comparable to several of the surviving
effects.

**What would help.** An orthogonal, non-MS measure of total protein per parasite
for condition A - the same recommendation as report 03, now quantified. A
spike-in standard at known concentration would do the same job prospectively.
For the 0/5-in-one proteins, targeted PRM would decide absence versus
non-detection directly.

---

## 6 Recommendation for a primary thesis analysis

**Analysis C: the original normalisation with proDA, reported with the >=3/5
coverage annotation and the 16 robust results as the headline finding.**

The reasons, in order:

1. **The model choice is better supported than the normalisation choice.** The
   evidence that `lc_conmed` + limma reports proteins it cannot support is
   direct and quantitative: 42-89% of each hit list rests on proteins measured
   at most twice in a condition, and the fold changes for the 0/5 class are
   properties of the imputation. The evidence that either normalisation is
   correct is absent.
2. **Keep the original normalisation as primary** precisely because it is the
   delivered one and because the alternative cannot be shown to be better. Report
   B and D as the sensitivity analysis they are. This is also the honest reading
   of the 2 x 2: the normalisation axis is a sensitivity axis, the model axis is
   a correctness axis.
3. **Report A as the published comparison**, not as the result. It is
   reproduced exactly and should be shown, with the composition of its hit list
   (T3) beside it.
4. Because every proDA hit is also a limma hit, choosing C costs no finding that
   A supports with measurements. It only removes findings A supports with
   imputed values.

This recommendation is a judgement about which assumptions are checkable, not a
claim that fewer hits are better. If the orthogonal total-protein measurement
later shows condition A genuinely contains less protein per parasite, the
normalisation axis stops being a free choice and D becomes the defensible cell.
