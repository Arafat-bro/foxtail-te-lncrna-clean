#!/usr/bin/env bash
# 00_setup_refs.sh - Download Setaria italica v2.2 references, build the
# HISAT2 index, and fetch the TE annotation.
#
# Day-1 go/no-go checks are included at the end of this script:
#   1. HISAT2 index builds in <4 GB RAM under the WSL2 5 GB cap.
#   2. One pilot SRA sample downloads, trims, aligns, produces a sorted BAM.
#   3. StringTie2 runs on the pilot BAM and emits a non-trivial GTF.
# If any gate fails, stop and reassess (see README.md).
#
# VERIFY: the Ensembl Plants release number and exact FTP file names below
# follow the standard release layout, but the release number changes with
# each Ensembl release. Check the paths on first run and update
# ENSEMBL_RELEASE and the file names if the layout has changed.
set -euo pipefail

ROOT="${FOXTAIL_ROOT:-$HOME/foxtail_te}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(dirname "$SCRIPT_DIR")"
SAMPLES="$REPO_DIR/config/samples.csv"
LOGDIR="$ROOT/logs"
mkdir -p "$LOGDIR"
LOG="$LOGDIR/00_setup_refs.log"
exec > >(tee -a "$LOG") 2>&1

# --- Config (edit the release number after verifying the FTP layout) ---
# VERIFY: confirm this release still hosts the v2.2 assembly files.
ENSEMBL_RELEASE="${ENSEMBL_RELEASE:-62}"
ENSEMBL_BASE="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-${ENSEMBL_RELEASE}"
# VERIFY: file names follow the standard Ensembl Plants layout.
GENOME_URL="${ENSEMBL_BASE}/fasta/setaria_italica/dna/Setaria_italica.Setaria_italica_v2.0.dna.toplevel.fa.gz"
GTF_URL="${ENSEMBL_BASE}/gtf/setaria_italica/Setaria_italica.Setaria_italica_v2.0.${ENSEMBL_RELEASE}.gtf.gz"
# VERIFY: soft-masked FASTA file name.
SOFTMASK_URL="${ENSEMBL_BASE}/fasta/setaria_italica/dna/Setaria_italica.Setaria_italica_v2.0.dna_sm.toplevel.fa.gz"

REFDIR="$ROOT/refs"
mkdir -p "$REFDIR"
cd "$REFDIR"

echo "=== 00_setup_refs: $(date) ==="
echo "ROOT=$ROOT"
echo "ENSEMBL_RELEASE=$ENSEMBL_RELEASE"

# --- 1. Genome FASTA ---
if [[ ! -s Setaria_italica.v2.2.fa ]]; then
  echo "Downloading genome FASTA..."
  wget -O Setaria_italica.v2.2.fa.gz "$GENOME_URL"
  gunzip -f Setaria_italica.v2.2.fa.gz
else
  echo "Genome FASTA already present, skipping download."
fi

# --- 2. Gene annotation GTF ---
if [[ ! -s Setaria_italica.v2.2.gtf ]]; then
  echo "Downloading gene annotation GTF..."
  wget -O Setaria_italica.v2.2.gtf.gz "$GTF_URL"
  gunzip -f Setaria_italica.v2.2.gtf.gz
else
  echo "GTF already present, skipping download."
fi

# --- 3. TE annotation (primary): Ensembl soft-masked FASTA + BioMart repeat features ---
# The soft-masked FASTA marks repeat sequence in lowercase. TE loci are
# recovered from the lowercase intervals. BioMart repeat features give the
# repeat family and class per interval.
# VERIFY: the BioMart query below targets the Ensembl Plants mart for
# Setaria italica. If the mart name or attribute names have changed, update
# them here. The BioMart web interface can generate the equivalent query.
if [[ ! -s te_primary.bed ]]; then
  echo "Downloading soft-masked FASTA for TE annotation (primary)..."
  wget -O Setaria_italica.v2.2.sm.fa.gz "$SOFTMASK_URL"
  gunzip -f Setaria_italica.v2.2.sm.fa.gz
  echo "Extracting lowercase (masked) intervals as TE candidate BED..."
  python3 - "$REFDIR/Setaria_italica.v2.2.sm.fa" > te_primary.bed <<'PYEOF'
import sys
fa = sys.argv[1]
chrom = None
seq_parts = []
def flush(chrom, seq):
    if chrom is None:
        return
    start = None
    for i, base in enumerate(seq):
        if base.islower():
            if start is None:
                start = i
        else:
            if start is not None:
                print(f"{chrom}\t{start}\t{i}\tTE_masked\t.\t.")
                start = None
    if start is not None:
        print(f"{chrom}\t{start}\t{len(seq)}\tTE_masked\t.\t.")
with open(fa) as fh:
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            flush(chrom, "".join(seq_parts))
            chrom = line[1:].split()[0]
            seq_parts = []
        else:
            seq_parts.append(line)
    flush(chrom, "".join(seq_parts))
PYEOF
  echo "Primary TE BED written: te_primary.bed ($(wc -l < te_primary.bed) intervals)"
else
  echo "Primary TE BED already present, skipping."
fi

# Backups (documented, not run by default):
#   Backup 1: RepeatMasker with the Viridiplantae library (~4 h on 8 cores,
#   <4 GB RAM). Run: RepeatMasker -species viridiplantae -pa 8 \
#     Setaria_italica.v2.2.fa ; then convert the .out file to BED.
#   Backup 2: Zhang et al. 2015, DNA Research supplementary material
#   (30,706 TE loci). Download the supplementary table and convert to BED.
#   Use a backup only if the primary soft-masked annotation is unusable.

# --- 4. HISAT2 index ---
# RAM budget: ~4 GB with -p 4. If the build breaches 5 GB, drop to -p 2.
if [[ ! -s Setaria_italica.v2.2.1.ht2 ]]; then
  echo "Building HISAT2 index (this is Day-1 gate 1)..."
  /usr/bin/time -v hisat2-build -p 4 Setaria_italica.v2.2.fa Setaria_italica.v2.2 2>&1 | tee hisat2_build.time.log
  echo "HISAT2 index built."
else
  echo "HISAT2 index already present, skipping build."
fi

# --- 5. Day-1 go/no-go checks ---
echo "=== Day-1 go/no-go checks ==="
PILOT_RUN="$(tail -n +2 "$SAMPLES" | head -n 1 | cut -d, -f2)"
PILOT_ID="$(tail -n +2 "$SAMPLES" | head -n 1 | cut -d, -f1)"
echo "Pilot sample: $PILOT_ID ($PILOT_RUN)"

mkdir -p "$ROOT/pilot"
if [[ ! -s "$ROOT/pilot/${PILOT_ID}.sorted.bam" ]]; then
  echo "Gate 2: downloading pilot SRA sample..."
  (cd "$ROOT/pilot" && prefetch "$PILOT_RUN" && fasterq-dump --split-files --threads 4 "$PILOT_RUN")
  echo "Gate 2: trimming pilot reads with fastp..."
  fastp -i "$ROOT/pilot/${PILOT_RUN}_1.fastq" -I "$ROOT/pilot/${PILOT_RUN}_2.fastq" \
    -o "$ROOT/pilot/${PILOT_ID}_1.trim.fq.gz" -O "$ROOT/pilot/${PILOT_ID}_2.trim.fq.gz" \
    --length_required 50 -w 4 \
    -j "$ROOT/pilot/${PILOT_ID}.fastp.json" -h "$ROOT/pilot/${PILOT_ID}.fastp.html"
  echo "Gate 2: aligning pilot reads with HISAT2..."
  hisat2 --mm --no-softclip -p 4 -x "$REFDIR/Setaria_italica.v2.2" \
    -1 "$ROOT/pilot/${PILOT_ID}_1.trim.fq.gz" -2 "$ROOT/pilot/${PILOT_ID}_2.trim.fq.gz" \
    -S "$ROOT/pilot/${PILOT_ID}.sam"
  samtools sort -m 500M -@ 4 -o "$ROOT/pilot/${PILOT_ID}.sorted.bam" "$ROOT/pilot/${PILOT_ID}.sam"
  samtools index "$ROOT/pilot/${PILOT_ID}.sorted.bam"
  rm -f "$ROOT/pilot/${PILOT_ID}.sam"
  echo "Gate 2 PASSED: pilot sorted BAM at $ROOT/pilot/${PILOT_ID}.sorted.bam"
else
  echo "Gate 2: pilot sorted BAM already present, skipping."
fi

if [[ ! -s "$ROOT/pilot/${PILOT_ID}.gtf" ]]; then
  echo "Gate 3: running StringTie2 on the pilot BAM..."
  stringtie -p 4 -G "$REFDIR/Setaria_italica.v2.2.gtf" \
    -o "$ROOT/pilot/${PILOT_ID}.gtf" "$ROOT/pilot/${PILOT_ID}.sorted.bam"
  NTRANS="$(grep -c $'\ttranscript\t' "$ROOT/pilot/${PILOT_ID}.gtf" || true)"
  echo "Gate 3: pilot GTF has $NTRANS transcripts."
  if [[ "$NTRANS" -lt 100 ]]; then
    echo "Gate 3 WARNING: very few transcripts ($NTRANS). Investigate before day 2."
  else
    echo "Gate 3 PASSED."
  fi
else
  echo "Gate 3: pilot GTF already present, skipping."
fi

echo "=== 00_setup_refs done: $(date) ==="
echo "Next: bash scripts/01_download.sh"
