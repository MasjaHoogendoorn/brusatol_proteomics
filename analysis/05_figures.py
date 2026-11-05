#!/usr/bin/env python3
"""Stage 4 - every figure in the project.

All figures are defined in `pfxfig.py` and drawn through its `style()`, so they
share one visual language by construction. This script only chooses which to
draw, where to put them, and writes the captions.

  in   the ProteoFlux .h5ad, plus the tables stages 2 and 3 produced
  out  results/figures/main/           M1-M6, the scientific story
       results/figures/supplementary/  S1-S4, methodological diagnostics
       results/figures/FIGURES.md      captions and the colour contract
"""
from __future__ import annotations

import sys

import pandas as pd

import pfx
import pfxfig as F


def main(argv: list[str]) -> int:
    cfg = pfx.load_config(argv[0] if argv else None)
    base = cfg["output_dir"]
    main_dir = pfx.ensure_outdir(cfg, "figures/main")
    supp_dir = pfx.ensure_outdir(cfg, "figures/supplementary")
    filt_dir = pfx.ensure_outdir(cfg, "figures/filtering")
    F.style()

    problems = F.check_palette(cfg)
    if problems:
        raise SystemExit("palette contract violated:\n  " + "\n  ".join(problems))

    a = pfx.load_h5ad(cfg)
    master = pd.read_csv(base / "differential" / "integrated_results.csv.gz",
                         dtype={"protein_id": str})
    offs = pd.read_csv(base / "preprocessing" / "normalisation" /
                       "normalisation_offsets.csv", dtype={"sample": str})
    ncomp = pd.read_csv(base / "preprocessing" / "normalisation" /
                        "normalisation_foldchange_comparison.csv")

    main_man: list[tuple[str, str]] = []
    supp_man: list[tuple[str, str]] = []
    filt_man: list[tuple[str, str]] = []
    tbt_man: list[tuple[str, str]] = []

    print("main figures ->", main_dir)
    F.m1_missingness(a, cfg, main_dir, main_man, pfx)
    F.m2_preprocessing(a, cfg, main_dir, main_man, pfx)
    F.m3_pca(a, cfg, main_dir, main_man, pfx)
    F.m4_volcano(a, cfg, main_dir, main_man, pfx)
    F.m5_method_comparison(a, cfg, main_dir, main_man, pfx, master, ncomp)
    F.m6_examples(a, cfg, main_dir, main_man, pfx, master)

    print("supplementary figures ->", supp_dir)
    F.s1_correlation(a, cfg, supp_dir, supp_man, pfx)
    F.s2_detection(a, cfg, supp_dir, supp_man, pfx)
    F.s3_normalisation(a, cfg, supp_dir, supp_man, pfx, offs, ncomp)
    F.s4_significance_vs_evidence(a, cfg, supp_dir, supp_man, pfx)

    # stage 4 / 4b outputs; each block is skipped cleanly if its stage has not run
    fdir = base / "filtering"
    cdir = fdir / "contrast"
    rdir = fdir / "refit"
    if (fdir / "normalisation_offsets.csv").exists() and (rdir / "refit_offsets.csv").exists():
        print("filtering figures ->", filt_dir)
        F.f1_normalisation(
            cfg, filt_dir, filt_man,
            pd.read_csv(fdir / "normalisation_offsets.csv", dtype={"sample": str}),
            pd.read_csv(rdir / "refit_offsets.csv", dtype={"sample": str}), pfx)
    else:
        print("offset tables absent; skipping F1 (run 04_filtering.py and 04b)")

    if (fdir / "missingness_vs_abundance.csv.gz").exists():
        F.f2_missingness(
            cfg, filt_dir, filt_man,
            pd.read_csv(fdir / "missingness_vs_abundance.csv.gz",
                        dtype={"protein_id": str}),
            pd.read_csv(fdir / "asymmetric_detection.csv", dtype={"protein_id": str}),
            None, pfx)
    else:
        print("missingness table absent; skipping F2 (run 04_filtering.py)")

    if (cdir / "analysis_a_by_strategy.csv").exists() and (rdir / "refit_long.csv.gz").exists():
        refit = pd.read_csv(rdir / "refit_long.csv.gz", dtype={"protein_id": str})
        F.f3_differential(
            cfg, filt_dir, filt_man,
            pd.read_csv(cdir / "analysis_a_by_strategy.csv"),
            pd.read_csv(cdir / "analysis_b_by_strategy.csv"),
            pd.read_csv(cdir / "global_vs_contrast_filter.csv"),
            refit, None, cfg["qvalue_threshold"], pfx)
        # the exhaustive grids are evidence for F3, not arguments of their own
        F.s5_filtered_volcano_grid(
            cfg, supp_dir, supp_man,
            pd.read_csv(cdir / "analysis_a_per_protein.csv.gz",
                        dtype={"protein_id": str}), pfx)
        F.s6_refit_volcano_grid(cfg, supp_dir, supp_man, refit, pfx)
        # interactive companion to S5: an exploration tool, not a figure of record
        try:
            import plotly  # noqa: F401
        except ImportError:
            print("plotly absent; skipping the interactive companion to S5")
        else:
            idir = pfx.ensure_outdir(cfg, "figures/interactive")
            alongs = pd.read_csv(cdir / "analysis_a_per_protein.csv.gz",
                                 dtype={"protein_id": str})
            amaster = pd.read_csv(cdir / "integrated_results.csv.gz",
                                  dtype={"protein_id": str})
            F.s5_interactive(cfg, idir, alongs, amaster, pfx)
            # the same grid drawn with ProteoFlux's delivered statistics only
            F.biozentrum_volcano_interactive(cfg, idir, alongs, amaster, pfx)
            F.biozentrum_volcano_workbook(cfg, idir, alongs, amaster, pfx)
    else:
        print("contrast tables absent; skipping F3/S5/S6 (run 04b_contrast_filtering.py)")


    # stage 7 outputs
    tdir = base / "two_by_two"
    if (tdir / "integrated_per_protein.csv.gz").exists():
        tfig_dir = pfx.ensure_outdir(cfg, "figures/two_by_two")
        print("2x2 figures ->", tfig_dir)
        integrated = pd.read_csv(tdir / "integrated_per_protein.csv.gz",
                                 dtype={"protein_id": str})
        F.t1_normalisation(
            cfg, tfig_dir, tbt_man,
            pd.read_csv(tdir / "normalisation_offsets.csv", dtype={"sample": str}),
            pd.read_csv(tdir / "normalisation_effect_on_foldchange.csv"))
        F.t2_foldchange_agreement(cfg, tfig_dir, tbt_man, integrated, pfx)
        counts22 = pd.read_csv(tdir / "significance_counts.csv")
        F.t3_significance_composition(cfg, tfig_dir, tbt_man, integrated, counts22, pfx)
        try:
            import plotly  # noqa: F401
        except ImportError:
            print("plotly absent; skipping the 2x2 interactive summary")
        else:
            import json
            F.two_by_two_interactive(
                cfg, pfx.ensure_outdir(cfg, "figures/interactive"), counts22,
                integrated,
                pd.read_csv(tdir / "robust_proteins.csv", dtype={"protein_id": str}),
                json.loads((tdir / "validation.json").read_text()), pfx)
    else:
        print("2x2 tables absent; skipping T1-T3 (run 07_two_by_two.py and 07b)")

    f = cfg["figures"]
    L = ["# Figures\n",
         f"All figures are {f.get('width_mm', 180)} mm wide and exported as "
         f"{', '.join(f['formats'])} (PNG at {f['png_dpi']} dpi), with `pdf.fonttype` 42 "
         "and `svg.fonttype` none so text stays editable. They are generated by "
         "`05_figures.py` from the definitions in `pfxfig.py`; the style and palette are "
         "applied there once rather than per figure.\n",
         "## Colour\n",
         "Hue means **condition** and nothing else: "
         + ", ".join(f"{k} `{v}`" for k, v in f["condition_colors"].items()) + ".\n",
         "Observation coverage shares one accent hue split by fill, because the palette "
         "holds no second entry that is both distinct from the condition hues and separable "
         "from it: "
         + ", ".join(f"{f['coverage_labels'][k]} `{f['coverage_colors'][k]}`"
                     f"{' filled' if f['coverage_filled'][k] else ' open'}"
                     for k in F.COV_ORDER) + ".\n",
         f"Continuous maps use a single-hue ramp anchored on `#009E73`. `{f['neutral']}` is "
         f"neutral ink for non-condition categories. `{f['annotation_red']}` is reserved for "
         "thresholds and guide lines and is never a data series. Every data colour is "
         "Okabe-Ito; `pfxfig.check_palette()` enforces this and `05_figures.py` refuses to "
         "run if it fails.\n",
         "## Main figures\n",
         "The scientific story, in order.\n",
         "| Figure | Caption |", "|---|---|"]
    for name, cap in main_man:
        L.append(f"| `{name}` | {cap} |")
    L += ["", "## Supplementary figures\n",
          "Methodological diagnostics. Each supports a claim made in the main set rather "
          "than making one of its own.\n",
          "| Figure | Caption |", "|---|---|"]
    for name, cap in supp_man:
        L.append(f"| `{name}` | {cap} |")
    if filt_man:
        L += ["", "## Filtering figures\n",
              "Three figures in the order a reader needs them: what the choice of protein "
              "set does to the measurement scale (F1), what the missing values are (F2), "
              "and what both do to the reported result (F3). Each carries a declarative "
              "headline; `tests/test_figures.py` checks each headline against the tables "
              "it is drawn from. The exhaustive 3x4 volcano grids are supplementary "
              "(`S5`, `S6`): they are the evidence behind F3, not separate arguments.\n"
              "`figures/interactive/S5_filtered_volcano_grid.html` is a hover-enabled "
              "companion to S5, built from the same table and the same thresholds. It "
              "is an exploration tool, not a figure of record: the static S5 is what a "
              "thesis or a paper takes.\n",
              "| Figure | Caption |", "|---|---|"]
        for name, cap in filt_man:
            L.append(f"| `{name}` | {cap} |")
    if tbt_man:
        L += ["", "## The 2 x 2 (stage 7)\n",
              "Normalisation reference against inference method, on the same 3582 protein "
              "groups and the same 15 runs. T1 asks whether the reference moves the scale, "
              "T2 whether it moves the estimates and whether the model does, T3 what "
              "either does to the reported findings.\n",
              "| Figure | Caption |", "|---|---|"]
        for name, cap in tbt_man:
            L.append(f"| `{name}` | {cap} |")
    (base / "figures" / "FIGURES.md").write_text("\n".join(L))
    print("wrote", base / "figures" / "FIGURES.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
