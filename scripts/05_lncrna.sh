#!/usr/bin/env bash
# 05_lncrna.sh - lncRNA identification from the merged assembly.
#
# Steps: extract transcript sequences, CPC2 coding-potential filter,
# FEELnc classification. Emits the lncRNA GTF.
#
# Fallback: if fewer than 500 lncRNAs pass, relax the CPC2 cutoff and add
# PLEK as a second classifier (see the PLEK block at the end of this script).
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/05_lncrna.log"
exec > >(tee -a "$LOG") 2>&1

ASMDIR="$ROOT/assembly"
LNCDIR="$ROOT/lncrna"
mkdir -p "$LNCDIR"
REFDIR="$ROOT/refs"
GENOME="$REFDIR/Setaria_italica.v2.2.fa"
REFGTF="$REFDIR/Setaria_italica.v2.2.gtf"
MERGED="$ASMDIR/merged.gtf"

if [[ ! -s "$MERGED" ]]; then
  echo "ERROR: merged GTF not found at $MERGED. Run scripts/04_assemble.sh first."
  exit 1
fi

echo "=== 05_lncrna: $(date) ==="

# 1. Extract transcript sequences from the merged assembly.
if [[ ! -s "$LNCDIR/merged_transcripts.fa" ]]; then
  echo "Extracting transcript sequences (gffread)..."
  gffread -w "$LNCDIR/merged_transcripts.fa" -g "$GENOME" "$MERGED"
else
  echo "Transcript FASTA already present, skipping extraction."
fi

# 2. CPC2 coding-potential filter.
# CPC2 scores each transcript; non-coding transcripts are kept.
# Default cutoff: CPC2 labels a transcript coding or noncoding; we keep the
# noncoding set. If the lncRNA count is too low, relax by also keeping
# transcripts CPC2 calls coding with a low score (see fallback below).
if [[ ! -s "$LNCDIR/cpc2_output.txt" ]]; then
  echo "Running CPC2..."
  CPC2.py -i "$LNCDIR/merged_transcripts.fa" -o "$LNCDIR/cpc2_output"
else
  echo "CPC2 output already present, skipping."
fi

# Keep transcript IDs CPC2 calls noncoding.
if [[ ! -s "$LNCDIR/noncoding_ids.txt" ]]; then
  awk -F'\t' 'NR > 1 && $7 == "noncoding" {print $1}' "$LNCDIR/cpc2_output.txt" > "$LNCDIR/noncoding_ids.txt"
  echo "CPC2 noncoding transcripts: $(wc -l < "$LNCDIR/noncoding_ids.txt")"
fi

# 3. FEELnc classification.
# FEELnc needs a reference annotation to classify transcripts against known
# genes (genic, intergenic, antisense, and so on).
# NOTE: FEELnc_codpot.pl names its output after the input file
# (<input>.codpot.out) inside --outdir. The glob below finds it regardless
# of the exact name; verify the file on first run.
FEELNC_OUT="$(ls "$LNCDIR"/*.codpot.out 2>/dev/null | head -n 1 || true)"
if [[ -z "$FEELNC_OUT" ]]; then
  echo "Running FEELnc filter and classifier..."
  FEELnc_filter.pl -i "$MERGED" -a "$REFGTF" > "$LNCDIR/feelnc_candidate.gtf"
  FEELnc_codpot.pl -i "$LNCDIR/feelnc_candidate.gtf" -a "$REFGTF" \
    -g "$GENOME" --mode=shuffle --outdir="$LNCDIR"
  FEELNC_OUT="$(ls "$LNCDIR"/*.codpot.out 2>/dev/null | head -n 1 || true)"
fi
if [[ -z "$FEELNC_OUT" ]]; then
  echo "ERROR: FEELnc codpot output not found. Check the FEELnc log and the --outdir naming."
  exit 1
fi
echo "FEELnc codpot output: $FEELNC_OUT"

# 4. Intersect: transcripts that are both CPC2-noncoding and FEELnc lncRNA
# candidates become the lncRNA set.
LNC_GTF="$LNCDIR/lncrna.gtf"
if [[ ! -s "$LNC_GTF" ]]; then
  echo "Building lncRNA GTF..."
  python3 - "$MERGED" "$LNCDIR/noncoding_ids.txt" "$FEELNC_OUT" "$LNC_GTF" <<'PYEOF'
import sys
merged_gtf, noncoding_ids, feelnc_out, out_gtf = sys.argv[1:5]
noncoding = set()
with open(noncoding_ids) as fh:
    for line in fh:
        noncoding.add(line.strip())
# FEELnc codpot output lists transcript IDs with a coding potential label.
feelnc_lnc = set()
with open(feelnc_out) as fh:
    header = fh.readline().rstrip("\n").split("\t")
    try:
        id_col = header.index("transcript_id")
        label_col = header.index("label")
    except ValueError:
        id_col, label_col = 0, 1
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= max(id_col, label_col):
            continue
        if parts[label_col].strip().lower() in ("lncrna", "noncoding"):
            feelnc_lnc.add(parts[id_col].strip())
keep = noncoding & feelnc_lnc
print(f"CPC2 noncoding: {len(noncoding)}; FEELnc lncRNA: {len(feelnc_lnc)}; overlap: {len(keep)}", file=sys.stderr)
with open(merged_gtf) as fin, open(out_gtf, "w") as fout:
    for line in fin:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            continue
        attrs = fields[8]
        tid = None
        for item in attrs.split(";"):
            item = item.strip()
            if item.startswith("transcript_id"):
                tid = item.split('"')[1]
                break
        if tid is not None and tid in keep:
            fout.write(line)
PYEOF
  N_LNC="$(grep -c $'\ttranscript\t' "$LNC_GTF" || true)"
  echo "lncRNA transcripts in $LNC_GTF: $N_LNC"
  if [[ "$N_LNC" -lt 500 ]]; then
    echo "WARNING: fewer than 500 lncRNAs ($N_LNC). See the PLEK fallback below."
  fi
else
  echo "lncRNA GTF already present, skipping."
fi

# PLEK fallback (run only if the lncRNA count is below 500):
#   PLEK.py -fasta "$LNCDIR/merged_transcripts.fa" -out "$LNCDIR/plek_out"
#   Then keep transcripts PLEK calls noncoding, intersect them with the
#   CPC2-noncoding set, and rebuild the lncRNA GTF with the same Python
#   block above (replace the FEELnc input with the PLEK noncoding list).
#   Also consider relaxing the CPC2 cutoff: keep transcripts with a CPC2
#   coding probability below 0.5 instead of only the labelled noncoding set.

echo "=== 05_lncrna done: $(date) ==="
echo "Next: bash scripts/06_te_overlap.sh"
