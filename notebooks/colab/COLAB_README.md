# Foxtail TE-lncRNA project on Google Colab

Run the analysis in Google Colab instead of WSL2. The notebook is
`Foxtail_TE_lncRNA_Colab.ipynb` in this folder.

## How to open it

- **From GitHub:** open
  https://colab.research.google.com/github/Arafat-bro/foxtail-te-lncrna-clean/blob/master/notebooks/colab/Foxtail_TE_lncRNA_Colab.ipynb
  (or open the repo on GitHub and click "Open in Colab" at the top of the notebook).
- **From Drive:** upload the `.ipynb` file to Google Drive, right-click it,
  choose "Open with" and pick Google Colaboratory.

## First run: Drive authorisation

The first cell mounts Google Drive. Colab shows a Google account prompt:
click through it and allow access. All project data lives in the Drive folder
`foxtail_te`, so the work survives when a Colab session ends. Do not delete
that folder or the `progress.csv` checkpoint file inside it mid-batch.

## Run order

1. **Section 0 (Setup):** mount Drive, clone the repo, check RAM and disk.
2. **Section 1 (Install tools):** Mambaforge plus one combined environment
   (`foxtail-colab`). Slow: 10-25 minutes for the environment solve.
   Re-run this section at the start of every new session.
3. **Section 2 (Reference):** download the NCBI genome and annotation,
   build the HISAT2 index. Day-1 go/no-go checks are included.
4. **Section 3 (Pilot, one sample SRR34847648):** download, trim, align,
   assemble, CPC2 + FEELnc, TE overlap, and the strandedness test that sets
   the featureCounts `-s` flag. Run this first and check the numbers.
5. **Section 4 (Full batch, 24 samples):** run ONLY after the pilot passes.
   Samples are processed in pairs, FASTQ files are deleted after each pair,
   and `progress.csv` checkpoints finished samples so a new session resumes
   cleanly. Then merge, lncRNA classification, TE overlap, featureCounts,
   DESeq2 and figures.
6. **Section 5 (Summary):** prints the run summary and the two VERIFY items.

## Free-tier limits (why batching and Drive matter)

Colab free tier gives about 12 GB RAM, 2 vCPUs, about 100 GB of local disk
(roughly 70 GB usable), and sessions end after about 12 hours or on idle.
All 24 FASTQ files together are 76.2 GB, so they can never all sit on Colab
disk at once. The notebook therefore processes samples in pairs and deletes
FASTQ files as soon as a pair is done. Expect the full batch to take about
8-12 hours of compute in total, spread over several sessions.

**BAMs and Drive space.** After each sample the BAM is copied to Drive only
if Drive still has more than 15 GB free. On a free 15 GB Drive plan the BAMs
will not fit on Drive at all. If a session ends before featureCounts runs,
samples whose BAMs were only on local disk must be re-aligned in the next
session. A Drive upgrade (or Colab Pro) removes this problem. The small
files (GTFs, counts, results, figures) always go to Drive and are safe.

## IMPORTANT: annotation caveat

The notebook uses the **NCBI Datasets annotation (GCF_000263155.2)**. The
genome sequence is the same underlying assembly as the paper's Phytozome
v2.2, so alignment is fine, but gene IDs are **NCBI IDs, not the paper's
Phytozome Seita IDs** (Seita.3G139400 and so on). For the final paper, get
the Phytozome v2.2 GTF (free Phytozome account), upload it to Drive, and
point the notebook at it (Section 2 of the notebook explains how). The TE
track is likewise a pilot track (repeat features from the NCBI GFF); the
final TE set should come from the Phytozome/RepeatMasker annotation. The
pilot validates the mechanics; the ID mapping is a known follow-up, not a
blocker for the pilot.

## Two VERIFY items (do not skip)

1. **Phytozome v2.2 GTF** for Seita IDs, before writing up the final paper.
2. **featureCounts strandedness** (`-s`): set it from the pilot test winner
   in Section 3, and state the value in the Methods.
