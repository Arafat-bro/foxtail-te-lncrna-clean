# Foxtail Kaggle — chunked runs (6 samples per session)

Decided 7 Dec 2026 ~09:53 Dhaka (user: "6 ta kore chalao").
The 24-sample single session was too tight for the 12h Kaggle limit, so v4 will
likely be cut off mid-batch. From now on: 6 samples per run (~2.5h each), 4 chunks.

## Design

- `build_kaggle.py` gains CHUNK_START / CHUNK_SIZE=6: the batch script processes
  only rows CHUNK_START..CHUNK_START+5 of the 24-row run table.
- Each chunk run saves to /kaggle/working: per-sample GTFs + flagstats +
  progress.csv AND its 6 BAMs (6 BAMs ~6-12 GB, fits the 20 GB working limit;
  verify size from the first chunk — if too big, drop to fewer per chunk).
- R-env install (DESeq2) is SKIPPED in chunk runs — it runs only in the merge
  session, saving ~30+ min per chunk.
- Final merge session: attach the 4 chunk outputs as input datasets, copy the
  24 BAMs to scratch, run featureCounts + lncRNA discovery (CPC2/FEELnc/CPAT) +
  TE overlap + DESeq2 + figures on all 24.
- progress.csv from earlier chunks is attached as input so nothing is redone;
  a sample whose GTF exists but BAM is missing is re-aligned only (existing
  resume logic in run_batch_kaggle.sh).

## Status

- v4 (full 24) still RUNNING as of 09:47 7 Dec; session ends ~10:00.
- Download cron `foxtail-kaggle-v4-download` fires 10:05 7 Dec, polls until the
  run finishes, downloads + unzips into runs/v4/.
- NEXT: after the download, read progress.csv for how many of 24 v4 finished,
  then build chunk 1 (samples N+1..N+6) and push as v5. Do NOT push a new
  version while v4 is still running — SaveKernel would terminate it.
