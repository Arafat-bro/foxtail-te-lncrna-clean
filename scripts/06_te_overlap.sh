#!/usr/bin/env bash
# 06_te_overlap.sh - Classify lncRNAs by TE overlap.
#
# A lncRNA is a TE-lncRNA when its exonic sequence overlaps a TE annotation
# by more than 50%, or when it is fully TE-derived (100% overlap).
# Emits the TE-lncRNA list, the TE-lncRNA GTF, and summary counts.
#
# RAM budget: bedtools <1 GB.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/06_te_overlap.log"
exec > >(tee -a "$LOG") 2>&1

LNCDIR="$ROOT/lncrna"
TEDIR="$ROOT/te"
mkdir -p "$TEDIR"
REFDIR="$ROOT/refs"
TE_BED="$REFDIR/te_primary.bed"
LNC_GTF="$LNCDIR/lncrna.gtf"

if [[ ! -s "$LNC_GTF" ]]; then
  echo "ERROR: lncRNA GTF not found at $LNC_GTF. Run scripts/05_lncrna.sh first."
  exit 1
fi
if [[ ! -s "$TE_BED" ]]; then
  echo "ERROR: TE annotation BED not found at $TE_BED. Run scripts/00_setup_refs.sh first."
  exit 1
fi

echo "=== 06_te_overlap: $(date) ==="

# 1. Extract exon intervals from the lncRNA GTF (transcript level, merged).
EXON_BED="$TEDIR/lncrna_exons.bed"
if [[ ! -s "$EXON_BED" ]]; then
  echo "Extracting lncRNA exon intervals..."
  awk -F'\t' '$3 == "exon" {print $1"\t"$4-1"\t"$5"\t"$9}' "$LNC_GTF" > "$EXON_BED"
fi

# 2. bedtools intersect: fraction of each exon covered by TE annotation.
# -wo reports the overlap length per exon; we then sum per transcript.
OVERLAP="$TEDIR/exon_te_overlap.txt"
if [[ ! -s "$OVERLAP" ]]; then
  echo "Intersecting lncRNA exons with TE annotation..."
  bedtools intersect -a "$EXON_BED" -b "$TE_BED" -wo > "$OVERLAP"
fi

# 3. Classify per transcript: TE overlap fraction = TE-covered exon bases /
# total exon bases. TE-lncRNA if fraction > 0.50 or fraction == 1.00.
TE_LIST="$TEDIR/te_lncrna_list.tsv"
TE_GTF="$TEDIR/te_lncrna.gtf"
SUMMARY="$TEDIR/te_overlap_summary.tsv"
if [[ ! -s "$TE_LIST" ]]; then
  echo "Classifying TE-lncRNAs..."
  python3 - "$LNC_GTF" "$EXON_BED" "$OVERLAP" "$TE_LIST" "$TE_GTF" "$SUMMARY" <<'PYEOF'
import sys, re
from collections import defaultdict
lnc_gtf, exon_bed, overlap_file, te_list, te_gtf, summary = sys.argv[1:7]

# Transcript ID from a GTF attribute string.
def get_tid(attrs):
    m = re.search(r'transcript_id "([^"]+)"', attrs)
    return m.group(1) if m else None

# Total exon length per transcript.
exon_len = defaultdict(int)
with open(exon_bed) as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        tid = get_tid(parts[3])
        if tid is None:
            continue
        exon_len[tid] += int(parts[2]) - int(parts[1])

# TE-covered exon bases per transcript (bedtools -wo overlap column).
te_cov = defaultdict(int)
with open(overlap_file) as fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        tid = get_tid(parts[3])
        if tid is None:
            continue
        te_cov[tid] += int(parts[-1])

rows = []
for tid, total in exon_len.items():
    frac = te_cov.get(tid, 0) / total if total > 0 else 0.0
    is_te = frac > 0.50
    rows.append((tid, total, te_cov.get(tid, 0), round(frac, 4), "TE-lncRNA" if is_te else "non-TE-lncRNA"))

with open(te_list, "w") as fout:
    fout.write("transcript_id\texon_length_bp\tte_overlap_bp\tte_fraction\tclass\n")
    for tid, total, cov, frac, cls in sorted(rows, key=lambda r: -r[3]):
        fout.write(f"{tid}\t{total}\t{cov}\t{frac}\t{cls}\n")

te_ids = {r[0] for r in rows if r[4] == "TE-lncRNA"}
with open(lnc_gtf) as fin, open(te_gtf, "w") as fout:
    for line in fin:
        if line.startswith("#"):
            continue
        tid = get_tid(line.split("\t")[8])
        if tid in te_ids:
            fout.write(line)

n_total = len(rows)
n_te = len(te_ids)
n_full = sum(1 for r in rows if r[3] == 1.0)
with open(summary, "w") as fout:
    fout.write("metric\tvalue\n")
    fout.write(f"total_lncrna_transcripts\t{n_total}\n")
    fout.write(f"te_lncrna_gt50pct\t{n_te}\n")
    fout.write(f"fully_te_derived_100pct\t{n_full}\n")
    fout.write(f"non_te_lncrna\t{n_total - n_te}\n")
print(f"Total lncRNAs: {n_total}; TE-lncRNAs (>50%): {n_te}; fully TE-derived: {n_full}", file=sys.stderr)
PYEOF
  echo "Summary:"
  cat "$SUMMARY"
else
  echo "TE-lncRNA list already present, skipping classification."
  cat "$SUMMARY"
fi

echo "=== 06_te_overlap done: $(date) ==="
echo "Next: bash scripts/07_counts.sh"
