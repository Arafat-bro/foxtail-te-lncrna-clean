#!/usr/bin/env bash
# 03_align.sh - HISAT2 alignment, samtools sort and index, per sample.
#
# Parameters match the paper: HISAT2 --mm --no-softclip, samtools sort
# -m 500M -@ 4.
# RAM budget: HISAT2 ~4 GB with -p 4. If the run breaches the 5 GB WSL2 cap,
# drop to -p 2 (edit HISAT_THREADS below) or switch the aligner to subjunc.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
SAMPLES="$REPO_DIR/config/samples.csv"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/03_align.log"
exec > >(tee -a "$LOG") 2>&1

# Fallback: set HISAT_THREADS=2 if HISAT2 breaches 5 GB RAM.
HISAT_THREADS="${HISAT_THREADS:-4}"
TRIMDIR="$ROOT/trimmed"
BAMDIR="$ROOT/bam"
mkdir -p "$BAMDIR"
REFDIR="$ROOT/refs"
INDEX="$REFDIR/Setaria_italica.v2.2"

if [[ ! -s "${INDEX}.1.ht2" ]]; then
  echo "ERROR: HISAT2 index not found at $INDEX. Run scripts/00_setup_refs.sh first."
  exit 1
fi

echo "=== 03_align: $(date) ==="
echo "HISAT2 threads: $HISAT_THREADS"

tail -n +2 "$SAMPLES" | while IFS=, read -r sample_id run_accession biosample genotype treatment timepoint replicate; do
  T1="$TRIMDIR/${sample_id}_1.trim.fq.gz"
  T2="$TRIMDIR/${sample_id}_2.trim.fq.gz"
  BAM="$BAMDIR/${sample_id}.sorted.bam"
  if [[ -s "$BAM" && -s "${BAM}.bai" ]]; then
    echo "SKIP $sample_id: sorted BAM already present."
    continue
  fi
  echo "HISAT2 $sample_id..."
  hisat2 --mm --no-softclip -p "$HISAT_THREADS" -x "$INDEX" \
    -1 "$T1" -2 "$T2" -S "$BAMDIR/${sample_id}.sam"
  samtools sort -m 500M -@ 4 -o "$BAM" "$BAMDIR/${sample_id}.sam"
  samtools index "$BAM"
  rm -f "$BAMDIR/${sample_id}.sam"
  echo "Done $sample_id: $(samtools flagstat "$BAM" | head -n 1)"
done

echo "=== 03_align done: $(date) ==="
echo "Next: bash scripts/04_assemble.sh"
