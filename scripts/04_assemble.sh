#!/usr/bin/env bash
# 04_assemble.sh - StringTie2 per-sample assembly, merge with the reference
# GTF, gffcompare.
#
# RAM budget: StringTie2 ~2 GB per sample; merge + gffcompare ~3 GB.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
SAMPLES="$REPO_DIR/config/samples.csv"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/04_assemble.log"
exec > >(tee -a "$LOG") 2>&1

BAMDIR="$ROOT/bam"
ASMDIR="$ROOT/assembly"
mkdir -p "$ASMDIR"
REFDIR="$ROOT/refs"
REFGTF="$REFDIR/Setaria_italica.v2.2.gtf"

if [[ ! -s "$REFGTF" ]]; then
  echo "ERROR: reference GTF not found at $REFGTF. Run scripts/00_setup_refs.sh first."
  exit 1
fi

echo "=== 04_assemble: $(date) ==="

# Per-sample assembly (guided by the reference annotation).
tail -n +2 "$SAMPLES" | while IFS=, read -r sample_id run_accession biosample genotype treatment timepoint replicate; do
  BAM="$BAMDIR/${sample_id}.sorted.bam"
  GTF="$ASMDIR/${sample_id}.gtf"
  if [[ -s "$GTF" ]]; then
    echo "SKIP $sample_id: assembly GTF already present."
    continue
  fi
  echo "StringTie2 $sample_id..."
  stringtie -p 4 -G "$REFGTF" -o "$GTF" "$BAM"
done

# Merge list for stringtie --merge.
MERGELIST="$ASMDIR/mergelist.txt"
: > "$MERGELIST"
tail -n +2 "$SAMPLES" | while IFS=, read -r sample_id run_accession biosample genotype treatment timepoint replicate; do
  echo "$ASMDIR/${sample_id}.gtf" >> "$MERGELIST"
done

MERGED="$ASMDIR/merged.gtf"
if [[ ! -s "$MERGED" ]]; then
  echo "Merging assemblies..."
  stringtie --merge -p 4 -G "$REFGTF" -o "$MERGED" "$MERGELIST"
else
  echo "Merged GTF already present, skipping merge."
fi

# Compare the merged assembly against the reference annotation.
if [[ ! -s "$ASMDIR/merged.gffcmp.stats" ]]; then
  echo "Running gffcompare..."
  gffcompare -r "$REFGTF" -o "$ASMDIR/merged" "$MERGED"
else
  echo "gffcompare output already present, skipping."
fi

echo "Merged transcripts: $(grep -c $'\ttranscript\t' "$MERGED")"
echo "=== 04_assemble done: $(date) ==="
echo "Next: bash scripts/05_lncrna.sh"
