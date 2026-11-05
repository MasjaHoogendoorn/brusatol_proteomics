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

Everything is now **Okabe-Ito** (Wong 2011, *Nature Methods* 8:441). Conditions hold
black, blue and orange. Of the five remaining entries, sky blue and vermillion sit too
close to the condition hues, yellow is too faint against white (1.32:1), and the two
survivors — bluish green `#009E73` and reddish purple `#CC79A7` — are only 0.036 apart in
relative luminance (deuteranopia ΔE 7.6), so they cannot both carry a coverage class.

Coverage therefore uses **one accent hue split by fill**, not a second hue:

| Channel | Meaning | Values |
|---|---|---|
| Hue | condition, everywhere | WT `#2B2B2B`, A `#0072B2`, B `#E69F00`. WT is Okabe-Ito's first entry printed as charcoal; it is the single project-wide value, pinned by a test. |
| Fill + shape on one accent | observation coverage | both ≥3/5 black ●, weaker 1–2/5 `#CC79A7` ○, one 0/5 `#CC79A7` ◆ |
| Red `#B02418` | annotation only (threshold lines) | never a data series |

Two earlier attempts were rejected on measurement, not taste. An all-grey three-step ramp
put the class that most needs flagging at 1.67:1 against white, the faintest of the three.
A follow-up used `#AA4499`, which is legible but is **not in the project palette**.

Validated with `python validate_palette.py "#000000,#CC79A7" --figure-spec`: greyscale
luminance gap 0.293, deuteranopia ΔE 68.2, contrast against white 21.0 and 3.1 to 1. The
old `evidence_colors` keys are kept in `config.yaml`, marked deprecated, so the historical
figures still render identically.

`#B02418` is kept for annotation because the figure specification reserves it for
threshold lines and callouts; it is not a data series and never encodes a value. Say the
word if you want that on Okabe-Ito vermillion `#D55E00` instead — the reason I did not
is that vermillion is the closest entry to condition B's orange.

## figR1 — Missingness

| Before (`fig01`) | After (`figR1`) |
|---|---|
| Panel B was a bar of the condition mean with SD, points on top | Panel B is the replicates and the median only — no bar, no error bar |
| Secondary right axis carrying median intensity in grey squares | Moved to its own panel C, sharing panel A's run axis |
| "worst run" callout with leader line | Removed — a judgement the data do not support |
| Value label printed on every bar | Removed — the axis already carries it |

Both panels are kept. A first revision collapsed this to a single panel; that went too
far, because the per-condition view is what makes the group difference legible, and it
was not something the brief asked to remove. What changed is that the condition panel no
longer draws a mean and an error bar over the top of the data — the five replicates and
their median *are* the summary.

The intensity information came back as **panel C**, which is where it belonged: its own
axis stacked under the missingness bars and sharing their run axis, rather than a second
scale competing inside panel A. Read together, run 008 is the tallest bar in A and the
lowest point in C. Run 008 is visible without being singled out by an annotation.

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
| Diagonal r = 1 anchored the colour scale | Diagonal left blank; scale spans the off-diagonal range |
| cividis, running dark blue to yellow | Single-hue ramp on Okabe-Ito bluish green `#009E73` |

cividis was rejected for a reason that only shows up in context: its endpoints are dark
blue and yellow, and the run labels beside the matrix are coloured by condition in blue
and orange, so the map read as if it encoded condition. The replacement is a single-hue
light-to-dark ramp anchored on `#009E73`, the one Okabe-Ito entry no other scale uses.
Luminance falls monotonically from 0.94 to 0.04, dark meaning more similar, and the
r = 1 diagonal is left blank so it neither anchors the scale nor attracts the eye.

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
| Four classes, two of them reusing condition hues | Three coverage classes: black, plus one Okabe-Ito accent split by fill |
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
| Readable at journal size | All four at 180 mm double column: figR1 180 × 74, figR2 180 × 62, figR3 180 × 72, figR4 180 × 68 mm. PDF/SVG/600-dpi PNG; `pdf.fonttype` 42 and `svg.fonttype` none, so text stays editable. Each rendered and inspected at size. |
| Continuous scale in-palette | The correlation map is a single-hue ramp anchored on Okabe-Ito `#009E73`, monotonic in luminance (0.94 to 0.04), tested. A continuous scale cannot be built from eight discrete colours, so tints of one palette hue are used rather than a new hue. |
| Coverage palette legible and in-palette | All data colours are Okabe-Ito, asserted by test. Distinct hues `#000000` and `#CC79A7`: greyscale gap 0.293, deuteranopia ΔE 68.2, contrast 21.0 and 3.1 to 1. The three classes have unique colour+fill+marker triples, and the flagged class is filled, diamond, and not the faintest. |
| Historical figures preserved | `fig01`, `fig03`, `fig05`, `fig06` and the rest unchanged on disk and still regenerated by their original scripts. |

### What the figures deliberately do not say

- They do not call condition A's lower detection technical. figR1's caption states the
  question is unresolved.
- figR3's caption no longer attributes the difference between correlation structures to
  imputation, because that comparison does not isolate it.
- figR2 does not present normalisation as an improvement, only as a transformation.
- figR4 presents ProteoFlux's statistics as ProteoFlux's, and shows coverage alongside
  them rather than implying significance means reliable measurement.

---

# Redesign of the filtering figures

The three filtering figures were rebuilt rather than restyled. What follows is
the reasoning, so the next person can disagree with it on the merits.

> **Naming note.** "F1-F5" below are the *old* filtering figure names. In the
> current set the three filtering figures are `F1_normalisation`,
> `F2_missingness` and `F3_differential`, and the two volcano grids became the
> supplementary `S5_filtered_volcano_grid` (descriptive) and
> `S6_refit_volcano_grid` (refit).

## What was wrong

**Five figures made three points.** F1 (normalisation), F2 (missingness), F3
(global-filter volcano grid), F4 (contrast-filter volcano grid), F5 (refit
volcano grid). F3 was wholly superseded by F4 once filtering became
contrast-specific, and three 3x4 grids of twelve volcanoes each is 36 panels
carrying what is essentially one number per panel.

**The figures explained their methods instead of stating their findings.** Every
panel carried a grey provenance strip, and F3's two-line footer was longer than
its axis labels. None of them said what the reader was supposed to conclude.
Titles were nouns: "Effect of protein filtering on the normalisation
correction".

**Two of them were the wrong plot.** F1's panel B (condition means) restated
panel A at lower resolution. F2 plotted abundance as a function of detection
count, which inverts the causal direction a reader has in mind - detection is
the outcome, abundance the predictor - and then spent a third of its area on a
table of counts.

**One was scientifically risky.** The volcano grids drew removed proteins in
grey at their original coordinates alongside retained proteins at recomputed
q-values. Two different q-value definitions in one coordinate system invites the
reading that a removed protein *lost* significance, which is not what happened
to it. An intermediate version of the redesign kept those points in a paler
grey, and for the refit grid drew them at their position in the no-filter
refit. That was still wrong, for the same reason in a weaker form: a point in a
panel implies it was part of that panel's analysis. **The grids now draw only
the proteins each analysis actually tested.** Grey means tested and below a
threshold, and nothing else.

**F1 showed the global filter after the analysis had moved to the
contrast-specific one.** Not wrong, but silently out of date.

## What replaced them

| | Question | Headline |
|---|---|---|
| F1 | Does the protein set move the measurement scale? | Coverage filtering moves the normalisation reference by condition; biological exclusions leave it unchanged |
| F2 | What are the missing values? | Detection probability rises with abundance, and condition A detects least at matched abundance |
| F3 | What do these choices do to the result? | Filtering and refitting, not the multiple-testing correction, remove almost all of the reported differences |

The order is deliberate: a reader cannot judge F3's hit counts without knowing
that the filter also moved the scale (F1) and what the missing values are (F2).

**F1** is now a paired dot plot: one row per MS run, a filled circle for the
coverage filter coloured by condition and an open triangle for the biological
exclusions, joined by a grey segment. The finding is visible in one glance -
every triangle sits on zero, the circles fan out by condition. The redundant
condition-mean panel was replaced with the question the project now asks: how
much does the *contrast-specific* filter shift each contrast's fold change
(+0.33, +0.01, +0.36). Panel titles name which filter each panel uses, so the
global and contrast-specific analyses are labelled rather than mixed.

**F2** panel A was inverted into a dose-response: detection rate against
abundance measured in the other two conditions, in deciles. Equal-sized bins
remove the need for a count table - the denominator is one number in the corner.
The A curve lying below WT and B across the range is the finding, and it is now
the first thing visible. Panel B keeps the exception that the headline does not
cover: the 32 proteins absent from one condition yet seen in all five runs of
both others, drawn over the abundance distribution with the tertile boundaries,
showing that none of them is high-abundance.

**F3** replaces twelve volcanoes with three panels that each answer a different
question: how many hits survive each analytical step (A, log axis, two visually
separate tracks for the two models), how many proteins each contrast is allowed
to test and how many the contrast-specific rule rescues (B), and how much the
estimates themselves move (C). The full grids moved to supplementary S5 and S6,
one per model, so the evidence is still there for anyone who wants it.

## Scientific-integrity rules the redesign follows

- **One model per coordinate system.** F3 panel A keeps the ProteoFlux track
  (circles) and the refit track (squares) on separate connecting lines and never
  joins them, because the step between them is not a filtering effect. S5 and S6
  are separate figures for the same reason.
- **Removal, re-correction and refitting are distinguished.** F3 panel B counts
  proteins, panel A counts hits, panel C measures estimate change. The caption
  names all three as distinct events.
- **No axis truncation and no hidden points.** Volcano rows share limits taken
  from the widest strategy in that row, computed over the points actually drawn,
  so a filtered panel cannot look narrower than it is and nothing is clipped.
- **One analysis per panel.** A volcano contains exactly the proteins its own
  fit tested. Proteins a filter removed are absent, not faded, because a drawn
  point reads as a tested point. Each panel states how many were tested and how
  many were significant, so a shrinking cloud cannot be mistaken for a shrinking
  result.
- **Colour carries direction.** A protein clearing both thresholds takes the
  colour of the condition it is higher in, so hue still means condition and the
  asymmetry of a contrast is visible without reading the axis.
- **Headlines are tested.** `tests/test_figures.py` re-derives each headline's
  claim from the analysis tables and fails if it stops being true. A declarative
  title is a claim, and a claim in this project has to be checkable.
- **Non-detection is never called absence.** F2's caption says low abundance
  elsewhere makes a detection-limit explanation plausible and does not establish
  one.

## Colour

Condition hue is unchanged in meaning and now reads WT `#2B2B2B`, A `#0072B2`,
B `#E69F00`; WT moved from pure black to charcoal because at 1.8 pt marker size
pure black dominates the chromatic hues. `#2B2B2B` is the only substitution the
palette contract permits, and `check_palette()` was extended to say so rather
than to ignore it. Filtering strategies are never given a condition hue: they
are distinguished by marker shape and fill. The one new accent, `#009E73`, marks
the rescued-protein category and the refit track; it is Okabe-Ito and is not a
condition colour.

## What remains unsatisfactory

- F3 panel C shows an almost-degenerate distribution for B vs WT (median +0.01,
  interquartile range narrower than the marker). It is honest but visually
  uninformative; a reader may mistake the absence of a box for missing data.
- F2 panel B's vertical placement of the 32 points is arbitrary jitter and has
  no quantitative meaning. The alternative - a rug or a strip plot on the axis -
  was harder to see against the histogram.
- The filtering set now carries declarative headlines while the main M1-M6 set
  still uses noun titles. That is inconsistent, and the main set should be
  brought in line next.
