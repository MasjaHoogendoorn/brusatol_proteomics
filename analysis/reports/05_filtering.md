# Protein filtering: what it changes and what it does not

> **Status.** Sections 1 and 2 (normalisation, missingness) are **current** and are
> not repeated in any later report. The coverage rule used throughout is the
> **global** one — >= 3 observed in every one of the three conditions — which is
> **superseded for the differential result** by the contrast-specific rule of
> report 06. The differential counts below are retained for comparison, not as the
> project's current filtering numbers; those are in report 06 and in
> `results/filtering/contrast/analysis_a_by_strategy.csv`.

Scientific assessment, stage `04_filtering.py`. Every number here is recomputed
from `layers['lognorm']` and `layers['raw']` of the ProteoFlux v1.10.4 output by
that stage; nothing was refitted and no ProteoFlux result was altered. Tables in
`results/filtering/`, figures F1-F3 in `results/figures/filtering/`.

**Four strategies** are compared throughout, all applied to the same 15 runs:

| strategy | rule | proteins retained |
|---|---|---|
| `original` | none (ProteoFlux as shipped) | 3582 |
| `coverage` | >= 3 observed values in **every** condition | 2802 |
| `biology` | drop the PI's 20 biological exclusion rules | 3430 |
| `combined` | both | 2719 |

The coverage rule is evaluated on `layers['raw']`, i.e. on measurements, never on
imputed cells. The 20 PI rules match 152 proteins in this dataset (160 expected;
the shortfall is the single rule `All proteins with the word "inner membrane
complex" in their names`, which matches fewer descriptions here than the PI's
list anticipated — a pinned test records this).

---

## 1. Normalization

**Observation.** ProteoFlux's normalization is a pure per-sample additive shift
in log2 space (verified: within a sample the applied shift varies by at most
2.9e-6 log2 across all 3582 proteins, and recomputing it from observed cells only
reproduces the applied offsets to 1.2e-6).
Recomputing that offset after each filter gives:

| | median offset change (log2) | max \|change\| |
|---|---|---|
| | WT / A / B | |
| `coverage` | **-0.075 / +0.277 / -0.118** | 0.403 |
| `biology` | -0.006 / +0.009 / +0.004 | **0.031** |
| `combined` | -0.072 / +0.277 / -0.124 | 0.409 |

**The PI's biological exclusions do not meaningfully change normalization.**
The largest single-run offset change is 0.031 log2 (2.2%), and the resulting
fold-change changes are smaller still: median -0.022 log2 for A_vs_WT, with
**zero** proteins moving by more than 0.1 log2 in any contrast and at most 4 sign
changes out of ~3300. For practical purposes the exclusion list is
abundance-neutral.

**The coverage filter does change normalization, and it does so
condition-specifically.** Condition A's offsets move *up* by a median 0.277 log2
while WT and B move *down* (-0.075, -0.118) — a differential shift of 0.352 log2
between A and WT. Propagated through, this moves A_vs_WT fold changes by a median
-0.328 log2 and A_vs_B by -0.361, with essentially every protein shifted past 0.1
log2 (3185/3355 and 3085/3317) and 47 sign changes in A_vs_WT. This is a
systematic, not a random, effect: it is one number per sample added to a whole
condition.

**Hypothesis** (not established here): the mechanism is that a per-sample median
sits on top of each sample's low-abundance tail, and condition A carries the most
of that tail (A has 765 proteins observed in <= 2 of 5 runs vs 270 in WT and 273
in B). Removing sparsely observed proteins therefore removes more mass from below
A's median than from WT's or B's, so A's median rises more. Figure F1 shows this
directly — PI-exclusion markers sit on zero across all 15 runs, coverage markers
deviate strongly and by condition.

**Consequence.** A filtered analysis is not simply the ProteoFlux analysis with
rows deleted. If the protein set is changed, the normalization offsets must be
re-estimated on that set, and the fold changes recomputed — using ProteoFlux's
own fold changes on a filtered set silently mixes two different normalizations.
Stage 4 quantifies the size of that error (`foldchange_shift_by_strategy.csv`)
rather than committing it.

---

## 2. Missingness

**Observation.** Missingness tracks abundance strongly. Using as a reference the
median normalized log2 intensity over **the other two conditions only** (so it
never uses the values that are missing), with tertile bands low < 16.35,
intermediate 16.35-18.89, high >= 18.89:

| missing in | observed <= 2 of 5 | low | high |
|---|---|---|---|
| WT | 270 | 83.7% | 0.4% |
| A | 765 | 84.6% | 0.7% |
| B | 273 | 93.0% | 1.1% |
| | | | |
| (contrast) observed 5 of 5 in A | 2145 | 2.6% | 65.2% |

Proteins never detected at all in a condition are the most extreme: n = 10 (WT),
225 (A), 77 (B), with median reference abundance 14.35 / 13.87 / 13.42 log2 —
roughly 3-5 log2 below the fully observed population.

**This is the signature of abundance-dependent dropout, not of random loss.**
The pattern is consistent with a detection limit: proteins fall out of a
condition because they sit near it, and they are already near it in the
conditions where they survive.

**The informative exception, stated separately.** Only **32** proteins are
missing in one condition while fully observed (5/5) in both others — the cases
the low-abundance explanation does not cover. Of these, **none are
high-abundance**: 26 are low-abundance and 6 intermediate; 4 are A 0/5, 26 are A
1/5, 2 are B 0/5 (5 of the 32 are also on the PI's exclusion list). They are
listed individually in `asymmetric_detection.csv` with peptide counts. Per the
brief, these are *not* being called technical artifacts; they are the only
candidates for genuine condition-specific absence, and a high-abundance protein
vanishing from a condition — the case that would demand a technical explanation —
does not occur in this dataset.

**Sample 008 is not the driver.** Run 008 carries the largest normalization
offset (+1.77 log2 original, +2.18 after coverage filtering). Holding it out
changes the count of proteins never observed in A from 225 to **227** (i.e. two
proteins were detected in 008 alone) and leaves the asymmetric A-0/5 count at 4.
A's missingness is a property of the condition, not of one run.

---

## 3. Biology (the PI's exclusion list)

**Observation.** The 152 matched proteins are modestly lower in abundance (median
16.70 vs 17.88 log2) and considerably sparser (mean 26.7% vs 12.6% missing) than
the rest, and only 83/152 (55%) pass the coverage filter versus 2719/3430 (79%).
So the list is enriched for exactly the proteins a coverage filter would remove
anyway — but it is not redundant with it: 83 of the 152 are removed only by the
biological rule.

**Analytically the list is close to inert.** It does not move normalization
(section 1), and in the differential comparison it removes 62 / 52 / 59 already
significant proteins from A_vs_WT / B_vs_WT / A_vs_B and promotes none. Its value
is interpretive — keeping variant surface antigens and stage-specific families
(PfEMP1, rifins, stevors, Pfmc-2TM, and the keyword rules for rhoptry, apical,
merozoite, gametocyte, reticulocyte and the rest) out of a biological narrative —
not statistical.

---

## 4. Differential abundance

Fold changes and p-values are ProteoFlux's own; only the BH correction is redone
inside each strategy's own testing universe, which is the one legitimate
recomputation when the universe changes.

| contrast | strategy | universe | sig. (original q) | sig. (BH in universe) | lost | gained |
|---|---|---|---|---|---|---|
| A_vs_WT | original | 3582 | 1103 | 1103 | 0 | 0 |
| | coverage | 2802 | 633 | **408** | 470 | 0 |
| | biology | 3430 | 1041 | 1037 | 62 | 0 |
| | combined | 2719 | 614 | **392** | 489 | 0 |
| B_vs_WT | original | 3582 | 282 | 282 | 0 | 0 |
| | coverage | 2802 | 30 | **8** | 252 | 0 |
| | biology | 3430 | 230 | 225 | 52 | 0 |
| | combined | 2719 | 19 | **3** | 263 | 0 |
| A_vs_B | original | 3582 | 641 | 641 | 0 | 0 |
| | coverage | 2802 | 271 | **13** | 370 | 0 |
| | biology | 3430 | 582 | 554 | 59 | 0 |
| | combined | 2719 | 260 | **4** | 381 | 0 |

**Observations.**

1. BH on the full 3582 reproduces the shipped q-values exactly (1103/282/641),
   which validates the recomputation.
2. `gained_by_smaller_universe` is **0 in every cell**. A smaller universe makes
   BH less conservative, so the usual expectation is that some borderline
   proteins gain significance. None do. The surviving significance is therefore
   not being propped up by the correction — it is being propped up by the
   p-values themselves, and the proteins that disappear disappear because they
   were removed, not because the threshold moved.
3. The coverage filter is where the counts collapse: 1103 -> 408, 282 -> 8,
   641 -> 13. Note the asymmetry between "sig. (original q)" and "BH in
   universe" within the coverage rows (633 -> 408, 30 -> 8, 271 -> 13): the
   difference is proteins that were significant at the original q but are not
   once q is recorrected on the surviving set — i.e. they sat just under 0.05 and
   the recorrection on 2802 features pushes them out. This is the opposite of
   point 2 and is the stronger signal: significance here is concentrated near
   the threshold.
4. This is consistent with, and independent of, the earlier finding (report 03)
   that ProteoFlux's significance counts are inflated by variance collapse: on
   2117 complete-case proteins a plain t-test finds 0 and proDA 3 where
   ProteoFlux reports 408. (That 408 is a coincidence of value, not the same
   number as the 408 in the coverage row above: one is ProteoFlux restricted to
   2117 complete-case proteins, the other is ProteoFlux re-corrected on the 2802
   proteins with >= 3 observations per condition.) Filtering removes the sparsely observed proteins that
   feed the variance collapse, and the counts fall accordingly.

**Hypothesis** (not tested here, deliberately — the brief excludes introducing a
missing-value method at this stage): the residual 408 / 8 / 13 in the coverage
strategy are still ProteoFlux eBayes numbers computed on an imputed matrix with a
contaminated variance prior, so they are an upper bound rather than an estimate.
Testing this requires refitting on the filtered set, which stage 4 does not do.

---

## 5. What this means for the analysis

- Report filtering as part of the method, not as a sensitivity check: the choice
  of protein set changes A_vs_WT from 1103 to 408 significant proteins and
  B_vs_WT from 282 to 8. These are not small perturbations of one conclusion,
  they are different conclusions.
- Never reuse ProteoFlux fold changes on a filtered protein set without
  re-normalizing. The error is a median 0.33 log2 on A_vs_WT and it has a sign.
- The PI's exclusion list can be applied or not applied without affecting the
  quantitative result. Apply it for interpretation.
- The 32 asymmetric proteins are the only genuine candidates for
  condition-specific presence/absence and deserve individual inspection rather
  than a statistical test.
