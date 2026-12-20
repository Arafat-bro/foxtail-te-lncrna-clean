# Foxtail TE-lncRNA — folder reorganization (9 Dec 2026)

Reorganized the local project folder into a standard bioinformatics layout, in
place. Nothing was pushed to GitHub. One duplicate file was deleted (see below);
everything else was moved, not deleted.

## Old → new moves

| Old path | New path |
|---|---|
| `SETUP.md` | `docs/SETUP.md` |
| `colab/COLAB_README.md` | `notebooks/colab/COLAB_README.md` |
| `colab/Foxtail_TE_lncRNA_Colab.ipynb` | `notebooks/colab/Foxtail_TE_lncRNA_Colab.ipynb` |
| `kaggle/Foxtail_TE_lncRNA_Kaggle.ipynb` | `notebooks/kaggle/Foxtail_TE_lncRNA_Kaggle.ipynb` |
| `kaggle/Foxtail_TE_lncRNA_Kaggle_Chunk1.ipynb` | `notebooks/kaggle/Foxtail_TE_lncRNA_Kaggle_Chunk1.ipynb` |
| `kaggle/Foxtail_TE_lncRNA_Kaggle.v3.ipynb` | `notebooks/kaggle/archive/Foxtail_TE_lncRNA_Kaggle.v3.ipynb` (archived, not deleted) |
| `kaggle/README.md` | `notebooks/kaggle/README.md` |
| `kaggle/build_chunk1.py`, `build_kaggle.py`, `check_batch_started.py`, `download_v4_output.py`, `fetch_live_log.py`, `upload_v4_dataset.py` | `scripts/kaggle/` (same filenames) |
| `kaggle/dataset/setaria_hexamer.tsv` | `data/cpat/setaria_hexamer.tsv` |
| `kaggle/dataset/setaria_cpat_model.logit.RData` | `data/cpat/setaria_cpat_model.logit.RData` |
| `kaggle/output_v4/DOWNLOAD_STATUS.md`, `progress.csv`, `download_part1.log`, `download_part2.log`, `signed_urls_part1.tsv`, `signed_urls_part2.tsv` | `runs/v4/` |
| `kaggle/output_v4/config/run_table.tsv` | `runs/v4/config/run_table.tsv` |
| `kaggle/output_v4/bam/*.flagstat.txt` (11) | `runs/v4/bam/` |
| `kaggle/output_v4/logs/*.fastp.html/.json` (22) | `runs/v4/logs/` |
| `kaggle/V4_DATASET_UPLOAD.md`, `v4_dataset_upload.log`, `v4_dataset_upload_state.json`, `v4_log_check.txt` | `runs/v4/` |
| `kaggle/CHUNK1_MONITOR.md`, `CHUNK1_RUN_SHEET.md`, `CHUNK_PLAN_2026-12-07.md`, `STATUS_2026-12-06_2146.md`, `STATUS_2026-12-06_v4.md` | `runs/chunk1/` |

Unchanged in place: `README.md`, `.gitignore`, `run_all.sh`, `config/`,
`envs/`, `scripts/00_setup_refs.sh` … `scripts/09_figures.R`, `docs/methods_skeleton.md`.

## Deleted (only one file + two empty dirs)

- `kaggle/output_v4/cpat/setaria_hexamer.tsv` — DELETED as a duplicate. It was
  byte-identical (md5 `c98361c71f6b835073287eba35eb3566`) to
  `kaggle/dataset/setaria_hexamer.tsv`, which is kept as `data/cpat/setaria_hexamer.tsv`.
- `kaggle/output_v4/assembly/` and `kaggle/outputs/` — empty directories, removed
  (no content). Old top-level `kaggle/` and `colab/` removed after everything moved out.

## Reference updates made

- `README.md` "Repository layout" section rewritten to the new layout.
- `notebooks/colab/COLAB_README.md`: GitHub "Open in Colab" URL updated from
  `blob/main/colab/...` to `blob/main/notebooks/colab/...`.
- `scripts/kaggle/download_v4_output.py`: `OUTDIR` now `.../runs/v4` (was
  `.../kaggle/output_v4`); docstring updated.
- `scripts/kaggle/upload_v4_dataset.py`: `BASE` now `.../runs/v4`; docstring
  "Source: runs/v4/"; `STATE` now `os.path.join(BASE, "v4_dataset_upload_state.json")`
  (was relative to the script's own directory, which would have resolved to the
  wrong place after the move).
- `scripts/kaggle/check_batch_started.py`: `KAGGLE` var replaced with `ROOT` +
  `OUT = {ROOT}/runs/v4/v4_log_check.txt` and
  `FETCH = {ROOT}/scripts/kaggle/fetch_live_log.py`; docstring updated.
- `scripts/kaggle/build_kaggle.py`: `OUT` now
  `{ROOT}/notebooks/kaggle/Foxtail_TE_lncRNA_Kaggle.ipynb` via
  `ROOT = dirname(dirname(HERE))`.
- `scripts/kaggle/build_chunk1.py`: `SRC`/`OUT` now under
  `{ROOT}/notebooks/kaggle/` via the same `ROOT`.
- `runs/chunk1/CHUNK_PLAN_2026-12-07.md`: "downloads + unzips into
  kaggle/output_v4/" → "runs/v4/".
- `.gitignore`: data-directory patterns (`raw/`, `bam/`, `logs/`, etc.) anchored
  to the repo root (`/raw/`, `/bam/`, `/logs/`, …) so the run records under
  `runs/v4/bam/` and `runs/v4/logs/` stay visible to git; added `*.RData` (see below).

## What was NOT changed (deliberately)

- **Kaggle/Colab platform paths inside notebooks and builders** (`/kaggle/input`,
  `/kaggle/temp`, `/kaggle/working`, and the Colab runtime `colab/bin` paths in
  the Colab notebook) are cloud-runtime paths, not repo paths. Left unchanged.
- **`notebooks/kaggle/README.md` `../colab/Foxtail_TE_lncRNA_Colab.ipynb`** —
  still correct after the move (resolves to `notebooks/colab/`), left unchanged.
- **Core pipeline untouched**: `scripts/00`–`09`, `run_all.sh`,
  `config/samples.csv`, `envs/*` — md5-verified identical to before the move.

## Notes for the push (main agent)

- **Binary file stays local**: `data/cpat/setaria_cpat_model.logit.RData`
  (3.5 MB, CPAT trained model) is now git-ignored via `*.RData`. The GitHub
  connector's snapshot push accepts UTF-8 text only, so a binary file in the
  manifest would reject the whole push. The model can be regenerated from
  `data/cpat/setaria_hexamer.tsv` if the professor needs it. Git manifest after
  this reorganization: 78 files (79 on disk minus the ignored `.RData`).
- **Default branch**: the GitHub repo's default branch is `master` (only
  `README.md`); the real work is on `main` (38 files, head `4aa4c73` as of
  8 Dec 2026). Push the new layout to `main`, and switch the repo's default
  branch to `main` so the repo URL shows the full project.
- **Extra run files preserved** beyond the original target list: `runs/v4/bam/`
  (11 flagstat), `runs/v4/logs/` (22 fastp html/json, 6.2 MB), and
  `runs/v4/v4_log_check.txt`. They are run records, kept visible by design.

## Verification (9 Dec 2026)

- Final tree: 79 files on disk (80 before − 1 deleted duplicate). No empty dirs.
- Every old file's content verified present in exactly one new location by md5
  (the 8 files whose md5 changed are the 8 intentionally edited files:
  `.gitignore`, `README.md`, `COLAB_README.md`, 5× `.py` in `scripts/kaggle/`).
- Stale old-path grep over `.py`/`.sh`/`.R`/`.md`/`.yaml`: clean (0 hits).
- All 4 notebooks parse as valid JSON (43/46/29/44 cells).
- All `.py` path constants resolve to existing files; both builders' `ROOT`
  computation resolves to the repo root; all 6 moved `.py` files compile.
- `git ls-files` manifest: 78 files; `runs/v4/bam/` + `runs/v4/logs/` visible
  (30 files); `.RData` excluded.
