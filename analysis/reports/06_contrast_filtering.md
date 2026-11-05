# Contrast-specific filtering: what it rescues, and what survives a refit

Scientific assessment, stages `04b_contrast_filtering.py` and `pf_refit.py`.
Tables in `results/filtering/contrast/` and `results/filtering/refit/`, figures
**S5** (descriptive) and **S6** (refit) in `results/figures/supplementary/`,
summarised by F3 in `results/figures/filtering/`. The global-filter results of
report 05 are kept unchanged for comparison and are superseded by this report
for the differential result.

**The rule.** A protein is eligible for a contrast when it has at least 3
observed values in *each of that contrast's two conditions*, counted on
`layers['raw']` before imputation. The third condition is not consulted. This
relaxes a requirement, so the contrast-specific set is a strict superset of the
global one — no protein is lost (verified as a test, and `lost_versus_global`
is 0 in every row).

| contrast | conditions | global >=3/5 | contrast >=3/5 | rescued |
|---|---|---|---|---|
| A vs WT | A, WT | 2802 | 2813 | **11** |
| B vs WT | B, WT | 2802 | **3213** | **411** |
| A vs B | A, B | 2802 | 2804 | **2** |

---

## 1 Two analyses, kept apart

Report 05 established that filtering the protein set changes the normalisation,
so "the old results with rows deleted" is not the same object as "an analysis of
the filtered set". Both are reported, and they are never mixed in one panel.

**Descriptive filtering** filters the shipped results. The fold changes, p-values,
BH q-values and the model are ProteoFlux's own and **none of them is recomputed**:
the filter changes only which proteins are reported. It answers *which published
results meet the new coverage requirement*. This is the current definition, it is
what S5 and F3 draw, and its column is `significant_original_q`.

Re-applying BH inside each smaller testing universe is a **third** object, not
this one. It is an exploratory sensitivity check on the multiple-testing
correction, kept as `q_recomputed` / `significant_recomputed_bh`, and it is drawn
in no figure. Where the two differ, the descriptive counts are the ones to quote:

| contrast | published | descriptive, filtered | *(exploratory: BH re-applied)* |
|---|---|---|---|
| A vs WT | 1103 | **637** | *415* |
| B vs WT | 282 | **53** | *22* |
| A vs B | 641 | **271** | *13* |

**Refit after filtering** refits: proteins are removed **before** median
equalisation, `lc_conmed` imputation and the limma eBayes fit, which are then
redone on the filtered protein set and on the contrast's own ten runs. These are
**new statistical estimates, not filtered original results**, and must never be
labelled as the original Biozentrum analysis. It answers *what an analysis built
for this comparison concludes*.

### The refit is ProteoFlux, not an imitation of it

`pf_refit.py` imports ProteoFlux v1.10.4's own `LC_ConMedImputer` and
`bh_qvalues`, uses the same inmoose limma calls as `limma_pipeline.py`, inlines
the four-line `median_equalization` branch of `preprocessing.py`, and reproduces
the fully-imputed neutralisation step. The checkout is pinned to tag v1.10.4,
commit `7853d7d`, which is the version recorded in the file
(`uns['proteoflux']['pf_version'] = '1.10.4'`).

**Control.** Refitting the shipped configuration unchanged — 15 runs, all 3582
proteins, one design — reproduces the shipped statistics to max |Δlog2FC| =
2.1e-6 and max |Δq| = 1.5e-5, with residual df 12 and the identical significant
counts 1103 / 282 / 641. Those residuals are float32 storage precision. Every
difference reported below is therefore caused by what was changed, not by the
reimplementation.

### ProteoFlux's contrast selection does not isolate preprocessing

This was checked in the source rather than assumed. `uns['analysis']
['separate_contrasts']` is **False** for this run, and in ProteoFlux that flag
is read only by `_build_limma_fit_plan` — it changes the design matrix and the
eBayes fit. Normalisation and imputation happen earlier, in `Preprocessor`, over
the whole matrix. Setting it to True would therefore give per-contrast *models*
on per-experiment *preprocessing*. Genuinely per-contrast normalisation requires
separate pairwise runs, which is what `pf_refit.py` does: each contrast gets its
own normalisation reference, its own imputation and its own eBayes prior.

**Consequence, stated explicitly:** a pairwise refit changes two things at once —
the protein set and the sample set. The `original` column of the refit is the
control that separates them. It applies no protein filter, so

- shipped → `original` is the pairwise-design effect,
- `original` → `coverage` is the filtering effect.

| contrast | shipped (15 runs) | pairwise, no filter | pairwise + contrast filter |
|---|---|---|---|
| A vs WT | 1103 | 666 | **15** |
| B vs WT | 282 | 242 | **14** |
| A vs B | 641 | 1076 | **25** |

Both effects are real and the filtering effect is much the larger. Note that
A vs B *gains* significance under the pairwise design (641 → 1076): dropping WT
changes the pooled variance prior. That is a warning against reading the
pairwise numbers as simply "more honest" — they are a different model, not a
corrected one.

---

## 2 The six questions

### How many additional proteins are retained?

11 for A vs WT, **411** for B vs WT, 2 for A vs B. The asymmetry is the whole
point: condition A is the sparsely detected one (765 proteins observed in at
most 2 of 5 A runs, versus 270 in WT and 273 in B — report 05), so any contrast
involving A is still limited by A's own coverage, and relaxing the requirement
on the third condition buys almost nothing. B vs WT is the contrast that was
being penalised for A's missingness, and it is the one that benefits.

### Does B vs WT retain substantially more well-measured proteins?

Yes, and this was the specific suspicion worth testing. 3213 instead of 2802
proteins, 411 rescued, of which **23 were significant in the shipped results**
and were being discarded for missingness in a condition that B vs WT does not
involve. After refitting, **4 of the 14 surviving B vs WT hits are rescued
proteins** — they are invisible under the global filter. For A vs WT the
equivalent number is 1 of 15, and for A vs B 0 of 25.

### How much does normalisation change under each contrast?

Measured as the net shift applied to that contrast's fold change inside its own
refit, relative to the same pairwise block with no protein filter:

| contrast | fold-change offset from filtering | median Δlog2FC over shared proteins |
|---|---|---|
| A vs WT | +0.329 | +0.329 (sd 0.035, max 0.494) |
| B vs WT | **+0.011** | +0.011 (sd 0.019, max 0.269) |
| A vs B | +0.360 | +0.360 (sd 0.031, max 0.484) |

**B vs WT is essentially free of the normalisation side-effect** that report 05
found for the global filter (+0.33 log2 on A vs WT). The reason is mechanical:
the contrast-specific filter removes only 369 of 3582 proteins from the B/WT
pair, so each run's median barely moves, whereas the pairs involving A lose ~780
proteins drawn from A's low-abundance tail. So contrast-specific filtering is
not merely more permissive for B vs WT — it is also less distorting.

### Which differential-abundance results remain supported after refitting?

| contrast | descriptive, filtered (S5) | refit (S6) | in both |
|---|---|---|---|
| A vs WT | 637 | **15** | 15 |
| B vs WT | 53 | **14** | 14 |
| A vs B | 271 | **25** | 21 |

Under the stricter combined strategy the refit gives 11 / **0** / 13, against a
descriptive 615 / 36 / 260.

Three observations. First, the two disagree by a factor of ~42 for A vs WT:
reporting the old results with rows deleted is far more permissive than redoing
the analysis, and the former must not be presented as a filtered *analysis*.
Second, every refit hit for A vs WT and for B vs WT is also in the descriptive
set, so the refit is a strict subset there; for A vs B it is not (4 of 25 are
new), because the pairwise prior differs. Third, **B vs WT drops to zero** once the
biological exclusions are also applied, so the 14 hits are not robust to that
choice and should be treated as provisional.

### Why the filtered and the refitted analysis disagree so sharply

The gap is not filtering. Holding the protein set fixed at the 2813 proteins
that pass the A vs WT filter, and changing only the model:

| fit | residual df | prior df | prior variance | q < 0.05 | and \|log2FC\| >= 1 |
|---|---|---|---|---|---|
| published q-values, filter only (**S5**) | 12 | 2.05 | 0.1008 | **637** | 254 |
| *published p-values, BH re-applied on 2813* | *12* | *2.05* | *0.1008* | *415* | *215* |
| refit, same 15 runs, 3-condition prior | 12 | 6.14 | 0.1551 | **47** | 41 |
| refit, 10 runs, pairwise prior (**S6**) | 8 | 6.71 | 0.2051 | **15** | 15 |

Every row tests the same 2813 proteins. The first row is what S5 draws: the
delivered q-values, with the filter removing proteins and nothing else. The
second is the exploratory BH re-correction, in italics because it is a
sensitivity check and is drawn in no figure; it is the correct row for isolating
the correction, and it shows the correction alone accounts for 637 to 415. The
step from 415 to 47 changes nothing but the matrix the p-values were computed
on, and it removes seven eighths of what remains; the pairwise design then
accounts for 47 to 15.

The mechanism is the empirical-Bayes prior, and the diagnostic is `df_prior`.
In the published fit it is **2.05** with a prior variance of 0.10 — limma has
concluded that protein variances are small and heterogeneous, so it moderates
weakly and lets small observed variances stand. That conclusion is drawn from a
matrix in which hundreds of features have *zero* within-condition variance,
because `lc_conmed` fills a condition observed once with that single value
repeated (report 05: 535 such blocks). Those features drag the fitted prior
down, and every ordinary protein is then tested against a variance floor that
is too low.

Requiring 3 observed values per condition deletes exactly those features. The
prior df triples and the prior variance doubles, moderation strengthens, and the
t-statistics shrink. So **S5 inherits the inflation**: it reports which published
hits happen to pass a coverage requirement, while carrying p-values computed
with a contaminated prior. S6 reports what a model fitted to the filtered data
concludes. S5 is a provenance statement about the old result; only S6 is an
analysis of the filtered data, and the two should never be quoted side by side
as if they were competing estimates.

This also explains A vs B rising from 641 to 1076 under the pairwise refit: WT
is the condition with the fewest sparsely observed proteins, so dropping it
leaves a prior estimated from the two noisier conditions.

### Effect-size threshold

Significance now requires q < 0.05 **and** |log2 fold change| >= 1; the q-only
count is kept in every table because the published ProteoFlux list is q-only.
The threshold matters where the hits are weak and barely at all where they are
not: A vs WT S5 falls 637 -> 254, while S6 stays 15 -> 15 and A vs WT combined
stays 11 -> 11. In other words every protein the refit calls significant already
exceeds two-fold, whereas most of what the descriptive filter retains does not.

The surviving hits are substantial in size (median |log2FC| 1.5–1.7, i.e.
~3-fold), consistent with report 03's finding that this design can only resolve
large effects.

### Do the biological exclusions materially affect normalisation?

No, and contrast-specific filtering does not change that conclusion. The median
offset change is +0.009 (A), +0.004 (B), −0.006 (WT) log2, and the net
fold-change offset is +0.022 / +0.013 / +0.009 for the three contrasts — an
order of magnitude below the coverage effect and below the measurement noise.
Removing those 152 proteins from a *displayed* result and removing them *before
normalisation* are therefore numerically interchangeable here. That is a
property of this dataset, not a general rule, and it is worth rechecking if the
list grows.

Their effect on significance is not negligible even though their effect on
normalisation is: in the refit they take A vs WT from 15 to 11 and B vs WT from
14 to 0. Those are proteins removed by name, not by evidence, so the honest
statement is that the biological exclusions do not bias the quantification but
do remove hits.

### What uncertainty remains?

- **The refit is still an imputation-based analysis.** `lc_conmed` draws missing
  values from the within-condition median with q25/q75 clipping; with 3 of 5
  observed, two of the five values in a group can still be invented. proDA
  (report 03) models dropout instead and found 3 hits for A vs WT; the refit
  finds 15. The truth is likely in that range, and neither number is a
  measurement.
- **Normalisation cannot settle condition A.** Every strategy here removes a
  global shift by construction, so none can distinguish "A has less protein" from
  "A was loaded differently". The +0.33 log2 that filtering moves A vs WT by is
  the same size as several of the surviving effects.
- **The pairwise design costs power and changes the prior.** Residual df falls
  from 12 to 8, and A vs B's count rose rather than fell, which shows the eBayes
  prior is doing visible work in both directions.
- **The 411 rescued proteins for B vs WT are, by construction, proteins missing
  in A.** They are eligible for B vs WT and the rescue is correct, but they are
  also the proteins most exposed to whatever caused A's detection deficit; if
  that cause is technical and run-correlated, it could touch their WT and B
  measurements too.
- **The worksheet still expects 160 rule occurrences where 154 are found.** The
  gap is the single `inner membrane complex` keyword rule and is pinned by a
  test, but it has not been resolved with the PI.

---

## 3 Count reconciliation

The biological-exclusion counts that appear across outputs are reconciled once,
in `exclusion_reconciliation.csv`, because they were previously easy to confuse:

| quantity | value |
|---|---|
| rules on the worksheet | 20 (11 explicit names, 9 keyword rules) |
| occurrences the worksheet expects | 160 |
| protein × rule matches found | 154 |
| distinct proteins excluded | **152** (2 proteins match two rules) |
| proteins retained | 3430 |
| excluded proteins that pass the global filter | 83 |
| excluded proteins that pass the A vs WT / B vs WT / A vs B filter | 90 / 111 / 83 |

Only **152** changes the protein set; 154 and 160 are match and expectation
counts and should never be quoted as protein numbers.

---

## 4 Reproduction

```bash
conda activate proteoflux-qc
export PROTEOFLUX_R="$HOME/miniforge3/envs/proteoflux-r"
export PROTEOFLUX_PY="$HOME/miniforge3/envs/proteoflux-pf/bin/python"
export PROTEOFLUX_SRC="$HOME/opt/proteoflux-v1.10.4"   # git clone -b v1.10.4
cd analysis && ./run.sh
```

Stage 4b alone: `python 04b_contrast_filtering.py config.yaml`. Without
`PROTEOFLUX_PY` the stage still runs and produces the filtered analysis, reporting that
the refit was skipped. `results/filtering/refit/refit_meta.json` records the
package versions, the residual df of every fit and the control agreement, so a
later run can be checked against this one.
