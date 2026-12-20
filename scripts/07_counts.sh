#!/usr/bin/env bash
# 07_counts.sh - featureCounts count matrix for TE-lncRNAs across all 24 BAMs.
#
# Counts are generated from the TE-lncRNA GTF (scripts/06_te_overlap.sh).
# Strandedness: the libraries are stranded (VAHTS Universal V6). The
# strandedness flag (-s) must be confirmed on first run: check the paper's
# library description and the pilot BAM strand balance, then set
# STRANDED=0, 1 or 2 below. Default here is 2 (reversely stranded), which
# is the common setting for this kit family; VERIFY before the full run.
#
# RAM budget: featureCounts ~2 GB with -T 4.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
SAMPLES="$REPO_DIR/config/samples.csv"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/07_counts.log"
exec > >(tee -a "$LOG") 2>&1

# VERIFY: confirm strandedness on first run (see header note).
STRANDED="${STRANDED:-2}"
BAMDIR="$ROOT/bam"
TEDIR="$ROOT/te"
COUNTDIR="$ROOT/counts"
mkdir -p "$COUNTDIR"
TE_GTF="$TEDIR/te_lncrna.gtf"

if [[ ! -s "$TE_GTF" ]]; then
  echo "ERROR: TE-lncRNA GTF not found at $TE_GTF. Run scripts/06_te_overlap.sh first."
  exit 1
fi

echo "=== 07_counts: $(date) ==="
echo "Strandedness flag (-s): $STRANDED"

BAMLIST="$COUNTDIR/bam_list.txt"
: > "$BAMLIST"
tail -n +2 "$SAMPLES" | while IFS=, read -r sample_id run_accession biosample genotype treatment timepoint replicate; do
  BAM="$BAMDIR/${sample_id}.sorted.bam"
  if [[ ! -s "$BAM" ]]; then
    echo "ERROR: BAM missing for $sample_id at $BAM. Run scripts/03_align.sh first."
    exit 1
  fi
  echo "$BAM" >> "$BAMLIST"
done

COUNTS="$COUNTDIR/te_lncrna_counts.txt"
if [[ ! -s "$COUNTS" ]]; then
  echo "Running featureCounts..."
  featureCounts -T 4 -s "$STRANDED" -p --countReadPairs \
    -a "$TE_GTF" -o "$COUNTS" $(cat "$BAMLIST")
else
  echo "Count matrix already present, skipping."
fi

# Tidy matrix: gene id + 24 sample columns, for DESeq2.
MATRIX="$COUNTDIR/te_lncrna_count_matrix.tsv"
if [[ ! -s "$MATRIX" ]]; then
  echo "Writing tidy count matrix..."
  python3 - "$COUNTS" "$MATRIX" <<'PYEOF'
import sys
counts_in, matrix_out = sys.argv[1:3]
with open(counts_in) as fin, open(matrix_out, "w") as fout:
    header = None
    for line in fin:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if header is None:
            header = parts
            samples = [p.split("/")[-1].replace(".sorted.bam", "") for p in parts[6:]]
            fout.write("transcript_id\t" + "\t".join(samples) + "\n")
            continue
        fout.write(parts[0] + "\t" + "\t".join(parts[6:]) + "\n")
PYEOF
  echo "Tidy matrix written: $MATRIX"
fi

echo "=== 07_counts done: $(date) ==="
echo "Next: Rscript scripts/08_deseq2.R"
