# Foxtail Chunk 1 — run sheet (7 Dec 2026)

Built 7 Dec 2026 with `build_chunk1.py` from the v4 full-batch notebook.
The v4 notebook was NOT modified.

## What chunk 1 runs

6 samples (run-table rows 10-15), about 2.5 hours of batch time plus setup
(tools install + HISAT2 index, roughly 30-40 min):

1. rdm12_CK_24h_rep1 — REDO (was partial in v4, no GTF saved)
2. rdm12_CK_24h_rep2
3. rdm12_CK_24h_rep3
4. JG21_INOC_12h_rep1
5. JG21_INOC_12h_rep2
6. JG21_INOC_12h_rep3

The first 9 samples already finished in v4 and their GTFs were recovered on
7 Dec 2026. They are NOT in this notebook, so nothing is re-run.

## Notebook

`Foxtail_TE_lncRNA_Kaggle_Chunk1.ipynb` — 29 cells. It stops after the batch
loop. The merge, CPAT, featureCounts, DESeq2 and figures cells are NOT in it;
they run in a final merge session once all 24 samples are done.

## How to start it (on Kaggle, his account)

1. Create a new Kaggle notebook (CPU, no GPU needed) and upload
   `Foxtail_TE_lncRNA_Kaggle_Chunk1.ipynb`, OR copy the v4 kernel and replace
   the notebook file.
2. Attach the input dataset `foxtail-cpat-model`
   (https://www.kaggle.com/datasets/arafatvai/foxtail-cpat-model) — the setup
   cell stops if the CPAT model files are not found under /kaggle/input.
3. Run cells top to bottom, in order. Do not skip the go/no-go checks
   (cell 21) before the batch.
4. Watch `progress.csv` — it checkpoints after every sample. If the session
   ends early, re-running the batch cell resumes from the last finished sample.

## What to download at the end (before the session ends)

From `/kaggle/working`:
- `assembly/` — 6 per-sample GTFs
- `bam/` — 6 flagstats AND 6 BAMs + .bai (real copies, saved by the last cell)
- `progress.csv`
- `fastp/` — 12 fastp reports (6 samples x 2 reads)

Check the total size first (`du -sh` is in the last cells). 6 BAMs are about
6-12 GB; if `/kaggle/working` is near the 20 GB limit, download the BAMs
first, then the GTFs and flagstats.

## After chunk 1

- 9 samples remain: chunks 2 and 3 (6 + 3 samples).
- Chunk 2 = rows 16-21: JG21_INOC_24h rep1-3, rdm12_INOC_12h rep1-3.
- Chunk 3 = rows 22-24: rdm12_INOC_24h rep1-3.
- Then a final merge session: merge the 24 GTFs, CPAT, featureCounts on the
  24 BAMs, DESeq2, figures. The merge session needs the 9 v4 GTFs + the 6
  chunk-1 GTFs/BAMs + the chunk-2/3 outputs.

## Notes

- The wheat project on the same Kaggle account is NOT touched by this kernel.
- Do NOT use the v4 full-batch notebook again — it would try all 24 samples
  and exceed the session limit, as it did on 7 Dec.
- Kaggle live status could not be checked from here (403 on 7 Dec); this
  run sheet is the preparation, the run itself is started by him on Kaggle.
