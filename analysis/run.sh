#!/usr/bin/env bash
# Run the whole audit locally. Usage: ./run.sh [config.yaml]
#   phase 1  inventory, QC audit, exploratory figures      -> results/{inventory,qc,figures}
#   phase 2  PCA / missingness diagnostics and figures     -> results/pca_missingness
#   phase 3  normalisation + proDA reanalysis               -> results/proda
#   phase 4  publication figures (revisions of 4 figures)   -> results/figures_publication
#
# Phase 3 needs R with Bioconductor proDA (see environment-r.yml). Point
# PROTEOFLUX_R at that env prefix, or pass --rscript to 07_proda_run.py.
# Set PRODA_LOO=1 to include the 15 leave-one-sample-out refits (~13 min).
set -euo pipefail
cd "$(dirname "$0")"
CONFIG="${1:-config.yaml}"
PYTHON="${PYTHON:-python}"

echo "== integrity and diagnostic tests =="
"$PYTHON" -m pytest test_integrity.py test_diagnostics.py test_proda.py \
                   test_figures_publication.py -q

echo "== 01 inventory =="             ; "$PYTHON" 01_inventory.py          "$CONFIG"
echo "== 02 qc audit =="              ; "$PYTHON" 02_qc_audit.py           "$CONFIG"
echo "== 03 figures (phase 1) =="     ; "$PYTHON" 03_figures.py            "$CONFIG"
echo "== 04 pca diagnostics =="       ; "$PYTHON" 04_pca_diagnostics.py    "$CONFIG"
echo "== 05 figures (phase 2) =="     ; "$PYTHON" 05_figures_diagnostics.py "$CONFIG"

echo "== 06 normalisation =="        ; "$PYTHON" 06_normalisation.py       "$CONFIG"
LOO_FLAG=""; [ "${PRODA_LOO:-0}" = "1" ] && LOO_FLAG="--loo"
echo "== 07 proDA (R) =="            ; "$PYTHON" 07_proda_run.py "$CONFIG" $LOO_FLAG
echo "== 08 integrate =="            ; "$PYTHON" 08_integrate.py           "$CONFIG"
echo "== 09 figures (phase 3) =="    ; "$PYTHON" 09_figures_proda.py       "$CONFIG"
echo "== 10 publication figures =="  ; "$PYTHON" 10_figures_publication.py "$CONFIG"

# The two assessments are written by hand, so they live in analysis/reports/ (the
# source of truth) and are copied into results/. results/ can be deleted and rebuilt
# without losing them.
echo "== copying authored reports =="
OUT=$("$PYTHON" -c "import pfqc;print(pfqc.load_config('$CONFIG')['output_dir'])")
install -D -m644 reports/ASSESSMENT.md          "$OUT/ASSESSMENT.md"
install -D -m644 reports/CRITICAL_ASSESSMENT.md "$OUT/pca_missingness/CRITICAL_ASSESSMENT.md"
install -D -m644 reports/PRODA_ASSESSMENT.md    "$OUT/proda/PRODA_ASSESSMENT.md"
install -D -m644 reports/FIGURE_REVISION.md    "$OUT/figures_publication/FIGURE_REVISION.md"
echo "done"
