#!/usr/bin/env bash
# 01_download.sh - Download raw reads for all 24 samples (PRJNA1299158).
#
# Uses prefetch + fasterq-dump per sample. Per-sample checkpointing: a sample
# is skipped when both FASTQ files already exist. Run under tmux so a dropped
# connection does not kill the download:
#   tmux new -s foxtail
#   bash scripts/01_download.sh
#   (detach with Ctrl-b then d; reattach with tmux attach -t foxtail)
#
# RAM budget: <1 GB.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
SAMPLES="$REPO_DIR/config/samples.csv"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/01_download.log"
exec > >(tee -a "$LOG") 2>&1

RAWDIR="$ROOT/raw"
mkdir -p "$RAWDIR"

echo "=== 01_download: $(date) ==="
echo "ROOT=$ROOT"
echo "Samples file: $SAMPLES"

tail -n +2 "$SAMPLES" | while IFS=, read -r sample_id run_accession biosample genotype treatment timepoint replicate; do
  R1="$RAWDIR/${sample_id}_1.fastq"
  R2="$RAWDIR/${sample_id}_2.fastq"
  if [[ -s "$R1" && -s "$R2" ]]; then
    echo "SKIP $sample_id ($run_accession): FASTQ files already present."
    continue
  fi
  echo "Downloading $sample_id ($run_accession)..."
  (cd "$RAWDIR" && prefetch "$run_accession")
  fasterq-dump --split-files --threads 4 --outdir "$RAWDIR" "$run_accession"
  # Rename fasterq-dump output (named by accession) to sample_id names.
  mv -f "$RAWDIR/${run_accession}_1.fastq" "$R1"
  mv -f "$RAWDIR/${run_accession}_2.fastq" "$R2"
  echo "Done $sample_id: $(du -h "$R1" "$R2" | awk '{print $1}' | tr '\n' ' ')"
done

echo "=== 01_download done: $(date) ==="
echo "Next: bash scripts/02_qc.sh"
