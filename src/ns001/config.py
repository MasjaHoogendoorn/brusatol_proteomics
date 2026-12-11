"""File locations and analysis settings for NS001. Change settings here only.

The statistical settings take effect when the notebook is run again; the model fits in
output/statistics/ do not depend on them (only scripts/fit_models.py changes those).
"""
from __future__ import annotations

import os
from pathlib import Path

# ----------------------------------------------------------------------------- locations
ROOT = Path(__file__).resolve().parents[2]
INPUT = ROOT / "input"
H5AD = INPUT / "20261014-145614_NS001_proteoflux_results.h5ad"           # ProteoFlux result from the Biozentrum
BIOLOGICAL_EXCLUSIONS = INPUT / "Potential Genes To Remove Based on Biology.xlsx"  # the PI's list

OUTPUT = ROOT / "output"
STATISTICS = OUTPUT / "statistics"          # normalised data and model fits (scripts/fit_models.py)
FIGURES = OUTPUT / "figures"
TABLES = OUTPUT / "tables"
SUPPLEMENTARY = OUTPUT / "supplementary"
EVALUATION = OUTPUT / "methodological_evaluation"

R_SCRIPT = Path(__file__).resolve().parent / "R" / "proda.R"
RSCRIPT = os.environ.get("NS001_RSCRIPT",
                         str(Path.home() / "miniforge3" / "envs" / "proteoflux-r" / "bin" / "Rscript"))

# ----------------------------------------------------------------------------- design
CONDITIONS = ("WT", "A", "B")                     # order of every table, axis and legend
CONTRASTS = ("A_vs_WT", "B_vs_WT", "A_vs_B")      # "<first>_vs_<second>": log2(first / second)
PAIRS = {c: tuple(c.split("_vs_")) for c in CONTRASTS}
LABEL = {c: c.replace("_vs_", " vs ") for c in CONTRASTS}

# The primary analysis: median normalisation on a common reference (the proteins measured in
# all 15 runs), then one proDA model of WT, A and B together, without imputation.
NORMALISATION = "common_reference"
NORMALISATIONS = ("all_proteins", "common_reference")   # all_proteins: Figure 3 and the methodological evaluation

# ----------------------------------------------------------------------------- reporting criteria
Q_CUTOFF = 0.05      # Benjamini-Hochberg-adjusted p-value, within each comparison
FC_CUTOFF = 1.0      # |log2 fold change|, i.e. at least twofold
MIN_RUNS = 3         # well quantified: measured in at least this many of the 5 runs of both conditions
