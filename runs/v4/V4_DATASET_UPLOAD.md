# Foxtail v4 outputs — Kaggle dataset upload

Uploaded 8 Dec 2026 ~08:56 Dhaka (after the v4 outputs were recovered 7 Dec).

- **Dataset:** https://www.kaggle.com/datasets/arafatvai/foxtail-v4-gtfs
- **Slug:** arafatvai/foxtail-v4-gtfs (private, CC0-1.0)
- **Title:** Foxtail v4 recovered outputs
- **Status:** READY (verified 8 Dec 2026 ~08:57 Dhaka)

## Contents

- **45 files, 505,025,083 bytes total** (local inventory vs Kaggle file list: all 45 names match, all sizes match byte-for-byte, nothing missing, nothing extra).
- 9 StringTie GTFs (JG21 CK 12h/24h + rdm12 CK 12h, ~53-57 MB each)
- 10 flagstat files
- 20 fastp reports (10 html + 10 json)
- progress.csv, config/run_table.tsv, cpat/setaria_hexamer.tsv
- DOWNLOAD_STATUS.md, download_part1.log, download_part2.log
- Excluded: signed_urls_part1.tsv and signed_urls_part2.tsv (expired signed URLs)

## Notes

- The dataset is FLAT: the blob upload keeps basenames only, so the
  assembly/ bam/ logs/ config/ cpat/ subdirectories are not preserved on
  Kaggle. All basenames are unique, so no file was lost. The final merge
  session should glob by filename (e.g. `*.gtf`) under
  `/kaggle/input/datasets/arafatvai/foxtail-v4-gtfs/`.
- No BAMs exist in this dataset: v4 never saved them. The 9 GTFs are the
  recovered assemblies; the merge session uses the chunk 1-3 BAMs plus
  these GTFs.
- The first status check right after creation returned a transient 403
  (PERMISSION_DENIED on GetDatasetStatus); a re-check minutes later
  returned READY and the full file list matched. No retry of the upload
  was needed; all 45 blob uploads succeeded on the first attempt.
- Driver: `upload_v4_dataset.py` (tokens in `v4_dataset_upload_state.json`,
  full log in `v4_dataset_upload.log`). Local files were NOT deleted or
  modified; this is verification only.
- The running chunk-1 kernel, the foxtail-cpat-model dataset and the wheat
  project were not touched.
