#!/usr/bin/env bash
# Run the whole workflow. Usage: ./run.sh [config.yaml]
#
#   stage 1  validation + QC        -> results/validation, results/qc
#   stage 2  preprocessing          -> results/preprocessing, results/differential/input
#   stage 3  differential (needs R) -> results/differential
#   stage 4  figures                -> results/figures/{main,supplementary}
#   stage 5  PRONE export (optional) -> results/prone_export
#
# Stage 3 needs R with Bioconductor proDA (environment-r.yml). Point
# PROTEOFLUX_R at that env prefix. Set PRODA_LOO=1 to include the 15
# leave-one-sample-out refits (adds roughly 13 minutes).
set -euo pipefail
cd "$(dirname "$0")"
CONFIG="${1:-config.yaml}"
PYTHON="${PYTHON:-python}"

echo "== tests =="
"$PYTHON" -m pytest tests -q

echo "== 1 validation and QC =="   ; "$PYTHON" 01_validate_qc.py   "$CONFIG"
echo "== 2 preprocessing =="       ; "$PYTHON" 02_preprocessing.py "$CONFIG"
LOO=""; [ "${PRODA_LOO:-0}" = "1" ] && LOO="--loo"
echo "== 3 differential (R) =="    ; "$PYTHON" 03_differential.py  "$CONFIG" $LOO
echo "== 4 figures =="             ; "$PYTHON" 04_figures.py       "$CONFIG"
# Hand-off for the external PRONE normalisation benchmark; not part of the analysis
# chain, so it is cheap and always run.
echo "== 5 PRONE export =="        ; "$PYTHON" 05_export_prone.py  "$CONFIG"

# The reports are written by hand and live in reports/; results/ is disposable.
echo "== copying reports =="
OUT=$("$PYTHON" -c "import pfx;print(pfx.load_config('$CONFIG')['output_dir'])")
install -d "$OUT/reports"
install -m644 reports/*.md "$OUT/reports/"
echo "done"
