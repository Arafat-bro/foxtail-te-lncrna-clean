#!/usr/bin/env bash
# 02_qc.sh - fastp QC and adapter trimming per sample, then MultiQC.
#
# Matches the paper: fastp, drop reads shorter than 50 bp.
# RAM budget: ~2 GB per sample.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
SAMPLES="$REPO_DIR/config/samples.csv"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/02_qc.log"
exec > >(tee -a "$LOG") 2>&1

RAWDIR="$ROOT/raw"
TRIMDIR="$ROOT/trimmed"
QCDIR="$ROOT/qc"
mkdir -p "$TRIMDIR" "$QCDIR"

echo "=== 02_qc: $(date) ==="

tail -n +2 "$SAMPLES" | while IFS=, read -r sample_id run_accession biosample genotype treatment timepoint replicate; do
  R1="$RAWDIR/${sample_id}_1.fastq"
  R2="$RAWDIR/${sample_id}_2.fastq"
  T1="$TRIMDIR/${sample_id}_1.trim.fq.gz"
  T2="$TRIMDIR/${sample_id}_2.trim.fq.gz"
  if [[ -s "$T1" && -s "$T2" ]]; then
    echo "SKIP $sample_id: trimmed FASTQ already present."
    continue
  fi
  echo "fastp $sample_id..."
  fastp -i "$R1" -I "$R2" -o "$T1" -O "$T2" \
    --length_required 50 -w 4 \
    -j "$QCDIR/${sample_id}.fastp.json" -h "$QCDIR/${sample_id}.fastp.html"
done

echo "Running MultiQC over $QCDIR..."
multiqc -o "$QCDIR/multiqc" -f "$QCDIR" "$RAWDIR" 2>/dev/null || multiqc -o "$QCDIR/multiqc" -f "$QCDIR"

echo "=== 02_qc done: $(date) ==="
echo "Next: bash scripts/03_align.sh"
