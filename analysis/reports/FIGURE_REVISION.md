# Figure revision - before and after

Written for the project scientist and whoever assembles the manuscript.

Four of the historical figures were rebuilt to publication standard as `figR1`-`figR4`
in `results/figures_publication/`. The originals are untouched and still regenerate from
`03_figures.py`, `05_figures_diagnostics.py` and `09_figures_proda.py`. No scientific
value was recomputed or changed.

---

## The one substantive error found

The old figures used **blue for condition A** and **blue again for "weakly observed"** in
the volcano, and amber for both condition B and "one side unobserved". Hue therefore meant
two different things depending on which figure you were looking at.

Coverage now uses neutral tones for the two well-measured classes and **one reserved
accent** for the class with no measurement at all, so hue stays with condition:

| Channel | Meaning | Values |
|---|---|---|
| Hue | condition, everywhere | WT `#000000`, A `#0072B2`, B `#E69F00` |
| Tone + shape | observation coverage | both ≥3/5 `#000000` ●, weaker 1-2/5 `#9E9E9E` ○, one 0/5 `#AA4499` ◆ |
| Red `#B02418` | annotation only (threshold lines) | never a data series |

An all-grey three-step ramp was tried first and **rejected**: it put the class that most
needs flagging at 1.67:1 contrast against white, and two greys were not separable at 2 pt.
The replacement keeps the bulk neutral and spends one colour where it earns its place.

Validated with `python validate_palette.py "#000000,#9E9E9E,#AA4499" --figure-spec`:
worst greyscale luminance gap 0.150, worst deuteranopia ΔE 15.8, contrast against white
21.0 / 2.7 / 5.3 to 1. `#AA4499` (Tol muted purple) is used for nothing else. The old
`evidence_colors` keys are kept in `config.yaml`, marked deprecated, so the historical
figures still render identically.

---

## figR1 — Missingness

| Before (`fig01`) | After (`figR1`) |
|---|---|
| Panel B was a bar of the condition mean with SD, points on top | Panel B is the replicates and the median only — no bar, no error bar |
| Secondary right axis carrying median intensity in grey squares | Removed — a second metric competing with the primary one |
| "worst run" callout with leader line | Removed — a judgement the data do not support |
| Value label printed on every bar | Removed — the axis already carries it |

Both panels are kept. A first revision collapsed this to a single panel; that went too
far, because the per-condition view is what makes the group difference legible, and it
was not something the brief asked to remove. What changed is that the condition panel no
longer draws a mean and an error bar over the top of the data — the five replicates and
their median *are* the summary.

The secondary intensity information was dropped rather than moved: it is already in
`results/qc/per_sample_qc.csv` and in `fig01`, and it was not needed to answer the
question this figure asks. Run 008 is visible as the tallest bar without being
singled out.

## figR2 — Intensity distributions

| Before (`fig03`) | After (`figR2`) |
|---|---|
| Three panels, the third using a different mark type (points and whiskers) | Three panels, all boxplots, so the stages are directly comparable |
| Imputed values shown per run, 30 overlapping elements | Imputed values pooled per condition, 6 boxes |
| "Raw" in the axis label | "Protein quantity", with `layers['lognorm']` named in the caption |
| In-panel legend overlapping the data | Two direct labels on the first pair |

The terminology matters: ProteoFlux's `raw` layer holds filtered, censored, directLFQ
rolled-up quantities, not instrument-level measurements, so calling it "raw intensity"
overstated what it is.

Panel B deliberately does **not** claim normalisation improved anything. The caption
states that equalising medians makes runs comparable on this scale but that each run's
reference is its own observed set, which differs between runs — the bias established in
the phase-2 audit.

## figR3 — Sample correlation

| Before (`fig05`) | After (`figR3`) |
|---|---|
| Two heatmaps of the same thing | A heatmap plus a panel that answers the question directly |
| Panel A used pairwise-complete proteins (**2167-3247 per pair**), panel B all 3582 | One fixed universe: the 2117 proteins measured in all 15 runs |
| Caption implied imputation caused the difference between panels | Claim withdrawn |
| Diagonal r = 1 anchored the colour scale | Diagonal masked; scale spans the off-diagonal range |

The second panel was not dropped, it was **replaced**. The old panel B was a redundant
heatmap; the new one splits the same 105 pairwise correlations into within- and
between-condition pairs, which is the question a reader actually brings to a correlation
heatmap. Its answer is unambiguous: median r is 0.979 between conditions against 0.932
(WT), 0.983 (A) and 0.991 (B) within, so within-WT is the *lowest* of the four, pulled
down by run 002. The conditions do not separate on measured values.

**This was the most serious issue.** The two old panels differed in *both* the protein
universe and the imputation, so the comparison could not attribute the difference to
imputation. Worse, restricting both panels to a fixed universe makes them identical,
because `X` equals `normalized` wherever nothing was imputed — which proves a correlation
heatmap cannot isolate the imputation effect at all. One honest panel replaces two
misleading ones.

What it now shows: on measured values alone, runs 001 and especially 002 correlate less
well with the rest, and **the conditions do not form blocks**. The scale is expanded
(0.88–1.00) and the caption says so.

## figR4 — Volcano

| Before (`fig06`) | After (`figR4`) |
|---|---|
| Four classes, two of them reusing condition hues | Three coverage classes, neutral plus one reserved accent |
| Leader-line labels and a counts box inside each panel | None — the legend sits below the figure |
| y-axis clipped at 1.16 × max | Shared axes across contrasts, nothing clipped |
| Per-panel axis ranges | Identical ranges, so the contrasts are comparable |

Significance and measurement evidence are now encoded on separate channels: vertical
position for q-value, shade and shape for coverage. The classification uses the **smaller**
of the two condition-specific counts, verified against the workbook's
`Observed_<contrast>` column, which is the *maximum* and would hide the weaker side.

---

## Main text versus supplementary

| Figure | Recommendation | Why |
|---|---|---|
| `figR4` volcano | **Main** | The central finding: ProteoFlux significance tracks measurement coverage |
| `figR1` missingness | **Main** | Condition A's deficit is the premise for everything else |
| `fig15` ProteoFlux vs proDA | **Main** | Where the two methods agree and where they do not |
| `fig17` representative proteins | **Main** | Lets a reader see the underlying measurements |
| `figR2` intensities | Supplementary | Methodological validation, not a finding |
| `figR3` correlation | Supplementary | Technical diagnostic; its result is "no condition structure" |
| `fig14` normalisation sensitivity | Supplementary | Important, but a methods argument |
| `fig16` statistical robustness | Supplementary | Supports the main claim rather than making it |
| `fig02`, `fig04`, `fig07`-`fig13` | Keep as internal diagnostics | Superseded or redundant for a manuscript; all still regenerate |

A manuscript needs four figures, not seventeen. The rest stay in the repository as
reproducible diagnostics.

---

## Quality-control report

All checks run by `test_figures_publication.py` (19 tests) and the verification in
`10_figures_publication.py`.

| Check | Result |
|---|---|
| No scientific values changed | Plotted fold changes and q-values match `varm['log2fc']` and `varm['q_ebayes']` with max abs difference **0.00e+00**. Nothing is recomputed. |
| Sample and protein identifiers aligned | 3582 unique protein IDs; all three contrasts cover all of them; sample order taken from `obs`, never positional. All joins by `protein_id`. |
| Coverage classifications correct | From the per-condition minimum, not the workbook maximum. A vs WT 2813 / 542 / 227, B vs WT 3213 / 282 / 87, A vs B 2804 / 513 / 265; each sums to 3582. Boundaries tested at 0-5. |
| Axes and labels describe the data | `layers['lognorm']`, `layers['normalized']` and `X` named explicitly; "protein quantity" not "raw intensity"; y-axis of figR4 states the statistics are ProteoFlux's. |
| Missing and imputed values not misleading | figR1 plots missingness of `layers['raw']`, which equals the imputed fraction of `X` exactly. figR2 A/B use the 46613 measured cells only; panel C separates measured from imputed. figR3 contains **0** imputed cells. No figure draws an imputed value as a measurement. |
| Nothing clipped | figR4 x and y limits verified to contain every point in all three contrasts. |
| Readable at journal size | All four at 180 mm double column: figR1 180 × 56, figR2 180 × 62, figR3 180 × 72, figR4 180 × 68 mm. PDF/SVG/600-dpi PNG; `pdf.fonttype` 42 and `svg.fonttype` none, so text stays editable. Each rendered and inspected at size. |
| Coverage palette legible | Flagged class `#AA4499` at 5.3:1 against white, with its own shape; greyscale gap ≥ 0.150, deuteranopia ΔE ≥ 15.8. Tested, including that the flagged class is not the faintest. |
| Historical figures preserved | `fig01`, `fig03`, `fig05`, `fig06` and the rest unchanged on disk and still regenerated by their original scripts. |

### What the figures deliberately do not say

- They do not call condition A's lower detection technical. figR1's caption states the
  question is unresolved.
- figR3's caption no longer attributes the difference between correlation structures to
  imputation, because that comparison does not isolate it.
- figR2 does not present normalisation as an improvement, only as a transformation.
- figR4 presents ProteoFlux's statistics as ProteoFlux's, and shows coverage alongside
  them rather than implying significance means reliable measurement.
