#!/usr/bin/env bash
# Run the whole workflow. Usage: ./run.sh [config.yaml]
#
#   stage 1  validation + QC        -> results/validation, results/qc
#   stage 2  preprocessing          -> results/preprocessing, results/differential/input
#   stage 3  differential (needs R) -> results/differential
#   stage 4  filtering              -> results/filtering
#   stage 4b contrast filtering     -> results/filtering/{contrast,refit}
#   stage 7  the 2x2 (needs both)  -> results/two_by_two
#   stage 5  figures                 -> results/figures/{main,supplementary,filtering}
#   stage 8  method comparison       -> results/figures/method_comparison,
#                                       results/method_comparison
#   stage 9  detection heatmap        -> results/figures/detection, results/detection
#   stage 10 conclusion               -> results/figures/conclusion, results/conclusion
#   stage 11 presentation slides      -> results/figures/presentation, results/presentation
#   stage 6  PRONE export            -> results/prone_export
#
# Stage 3 needs R with Bioconductor proDA (environment-r.yml). Point
# PROTEOFLUX_R at that env prefix. Stage 4b's refit needs an interpreter that
# can import proteoflux v1.10.4 and inmoose: point PROTEOFLUX_PY at it and
# PROTEOFLUX_SRC at the proteoflux checkout (see README). Without them the
# stage still runs and reports Analysis A only. Set PRODA_LOO=1 to include the 15
# leave-one-sample-out refits (adds roughly 13 minutes).
set -euo pipefail
cd "$(dirname "$0")"
CONFIG="${1:-config.yaml}"
PYTHON="${PYTHON:-python}"
# Stage 7 fits limma with ProteoFlux's own code, so it needs that
# interpreter; PROTEOFLUX_SRC must be on its path (see README).
TBT_PY="${PROTEOFLUX_PY:-$PYTHON}"
export PYTHONPATH="${PROTEOFLUX_SRC:+$PROTEOFLUX_SRC:}${PYTHONPATH:-}"

echo "== tests =="
"$PYTHON" -m pytest tests -q

echo "== 1 validation and QC =="   ; "$PYTHON" 01_validate_qc.py   "$CONFIG"
echo "== 2 preprocessing =="       ; "$PYTHON" 02_preprocessing.py "$CONFIG"
LOO=""; [ "${PRODA_LOO:-0}" = "1" ] && LOO="--loo"
echo "== 3 differential (R) =="    ; "$PYTHON" 03_differential.py  "$CONFIG" $LOO
echo "== 4 filtering =="           ; "$PYTHON" 04_filtering.py     "$CONFIG"
echo "== 4b contrast filtering ==" ; "$PYTHON" 04b_contrast_filtering.py "$CONFIG"
echo "== 7 the 2x2 =="             ; "$TBT_PY" 07_two_by_two.py   "$CONFIG"
echo "== 7b compare =="            ; "$PYTHON" 07b_two_by_two_compare.py "$CONFIG"
echo "== 5 figures =="             ; "$PYTHON" 05_figures.py       "$CONFIG"
# Stage 8 only reads stage 7's tables and redraws them; it fits nothing.
echo "== 8 method comparison =="   ; "$PYTHON" 08_method_comparison.py "$CONFIG"
# Stage 9 counts detections; it fits nothing and reads no imputed value.
echo "== 9 detection heatmap =="    ; "$PYTHON" 09_detection_heatmap.py "$CONFIG"
# Stage 10 redraws stages 4b and 7 side by side; it fits nothing.
echo "== 10 conclusion =="           ; "$PYTHON" 10_conclusion.py "$CONFIG"
# Stage 11 redraws stage 7 as presentation slides; it fits nothing.
echo "== 11 presentation =="         ; "$PYTHON" 11_presentation_overlap.py "$CONFIG"
# Hand-off for the external PRONE normalisation benchmark; not part of the analysis
# chain, so it is cheap and always run.
echo "== 6 PRONE export =="        ; "$PYTHON" 06_export_prone.py  "$CONFIG"

# The reports are written by hand and live in reports/; results/ is disposable.
echo "== copying reports =="
OUT=$("$PYTHON" -c "import pfx;print(pfx.load_config('$CONFIG')['output_dir'])")
install -d "$OUT/reports"
install -m644 reports/*.md "$OUT/reports/"
echo "done"
