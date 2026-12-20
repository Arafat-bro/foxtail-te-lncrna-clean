#!/usr/bin/env bash
# run_all.sh - Master driver for the foxtail TE-lncRNA pipeline, steps 00-07.
#
# Runs the shell steps in order with set -euo pipefail. Stops on the first
# failure. Each step logs to logs/ under the project root.
# R steps (08_deseq2.R, 09_figures.R) run separately:
#   Rscript scripts/08_deseq2.R
#   Rscript scripts/09_figures.R
#
# Usage: bash run_all.sh
#   (set FOXTAIL_ROOT to override the default ~/foxtail_te)
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
MASTER_LOG="$LOGDIR/run_all.log"
exec > >(tee -a "$MASTER_LOG") 2>&1

echo "=== run_all: $(date) ==="
echo "ROOT=$ROOT"
echo "Repo: $SCRIPT_DIR"

STEPS=(
  "00_setup_refs"
  "01_download"
  "02_qc"
  "03_align"
  "04_assemble"
  "05_lncrna"
  "06_te_overlap"
  "07_counts"
)

for step in "${STEPS[@]}"; do
  echo "--- Step $step ---"
  bash "$SCRIPT_DIR/scripts/${step}.sh"
  echo "--- Step $step OK: $(date) ---"
done

echo "=== run_all done: $(date) ==="
echo "Shell steps 00-07 complete."
echo "Next, run the R steps:"
echo "  Rscript scripts/08_deseq2.R"
echo "  Rscript scripts/09_figures.R"
