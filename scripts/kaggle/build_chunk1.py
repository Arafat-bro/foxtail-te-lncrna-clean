#!/usr/bin/env python3
"""Build the Foxtail chunk-1 Kaggle notebook from the v4 full-batch notebook.

Chunk 1 = run-table rows 10-15 (1-indexed), i.e. the next 6 samples after the
9 that finished in v4:
  rdm12_CK_24h_rep1 (redo, was partial), rdm12_CK_24h_rep2, rdm12_CK_24h_rep3,
  JG21_INOC_12h_rep1, JG21_INOC_12h_rep2, JG21_INOC_12h_rep3

Changes vs the v4 notebook (Foxtail_TE_lncRNA_Kaggle.ipynb):
  * cells 0-27 only (setup, tools, reference, batch, batch check). The merge /
    CPAT / featureCounts / DESeq2 / figures cells (28-45) are dropped: they need
    all 24 BAMs and belong in the final merge session.
  * run-table cell: sliced to rows 10-15 (0-indexed lines 9-14).
  * batch-run and batch-check comments reworded from 24 samples to 6.
  * batch-check cell: "24 BAMs" -> "6 BAMs"; "of 24 done" -> "of 6 done".
  * new final cell: copy the 6 sorted BAMs + .bai from scratch into $WORK/bam
    (real copies, not symlinks — symlinks die with the session; the merge
    session needs these BAMs). GTFs + flagstats + progress.csv are already
    written to $WORK by the batch script.
  * title cell reworded to Chunk 1.

Run:  python3 build_chunk1.py
Output: Foxtail_TE_lncRNA_Kaggle_Chunk1.ipynb (same directory).
The v4 notebook is NOT modified. Validate with: python3 -m json.tool on the
output, and check the run-table cell lists exactly the 6 samples above.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
NB = os.path.join(ROOT, "notebooks", "kaggle")
SRC = os.path.join(NB, "Foxtail_TE_lncRNA_Kaggle.ipynb")
OUT = os.path.join(NB, "Foxtail_TE_lncRNA_Kaggle_Chunk1.ipynb")

CHUNK_SAMPLES = [
    "rdm12_CK_24h_rep1",
    "rdm12_CK_24h_rep2",
    "rdm12_CK_24h_rep3",
    "JG21_INOC_12h_rep1",
    "JG21_INOC_12h_rep2",
    "JG21_INOC_12h_rep3",
]


def src(cell):
    return "".join(cell["source"])


def set_src(cell, text):
    cell["source"] = [text]


def main():
    with open(SRC) as fh:
        nb = json.load(fh)
    cells = nb["cells"]
    assert len(cells) == 46, f"v4 notebook has {len(cells)} cells, expected 46"
    assert "Full batch" in src(cells[22]), "cell 22 is not the batch heading"
    assert "run_table = " in src(cells[4]), "cell 4 is not the run-table cell"

    # --- run table: keep only rows 10-15 (0-indexed lines 9-14) ---
    rt = src(cells[4])
    start = rt.index("run_table = '''") + len("run_table = '''")
    end = rt.index("'''", start)
    lines = rt[start:end].splitlines()
    assert len(lines) == 24, f"run table has {len(lines)} rows, expected 24"
    chunk_lines = lines[9:15]
    got = [ln.split("\t")[0] for ln in chunk_lines]
    assert got == CHUNK_SAMPLES, f"slice mismatch: {got}"
    rt = (
        rt[:start]
        + "\n".join(chunk_lines)
        + rt[end:]
    )
    rt = rt.replace(
        "# Write the run table: sample_id, SRR accession, the two ENA FASTQ URLs, byte sizes.",
        "# Write the run table: CHUNK 1 only — samples 10-15 of the 24-sample run table\n"
        "# (rows 10-15: rdm12_CK_24h rep1-3, JG21_INOC_12h rep1-3). The first 9 samples\n"
        "# already finished in the v4 batch; their GTFs were recovered on 7 Dec 2026.\n"
        "# rdm12_CK_24h_rep1 is redone here (it was partial in v4).",
    )
    set_src(cells[4], rt)

    # --- title cell ---
    t0 = src(cells[0])
    t0 = t0.replace(
        "# Foxtail millet TE-lncRNAs on Kaggle",
        "# Foxtail millet TE-lncRNAs on Kaggle — CHUNK 1 (6 of 24 samples)",
    )
    t0 = t0.replace(
        "Reanalysis of Han et al. 2026 (BMC Plant Biology",
        "Reanalysis of Han et al. 2026 (BMC Plant Biology",
    )
    t0 += (
        "\n**Chunk 1 of 4** (decision 7 Dec 2026): 6 samples per session, about "
        "2.5 h. This notebook stops after the batch loop. It saves per-sample "
        "GTFs, flagstats, progress.csv AND the 6 BAMs to `/kaggle/working`.\n"
        "The merge, CPAT, featureCounts and DESeq2 steps run in a final merge "
        "session once all 24 samples are done.\n"
    )
    set_src(cells[0], t0)

    # --- batch heading (cell 22) ---
    h22 = src(cells[22])
    h22 = h22.replace(
        "## 3. Full batch: all 24 samples (pilot already passed on Colab)",
        "## 3. Chunk 1 batch: 6 samples (rows 10-15 of the run table)",
    )
    # --- batch heading body (cell 22): 24 BAMs do not fit -> 6 BAMs do fit,
    # and the final cell copies them to $WORK/bam (they are NOT lost) ---
    h22 = h22.replace(
        "**BAMs stay in scratch** (`/kaggle/temp/work/bam`)\n"
        "because 24 BAMs do not fit in the 20 GB `/kaggle/working` — they are needed for the\n"
        "featureCounts step later in this same session, and are lost when the session ends\n"
        "(the count matrix is the output that matters).",
        "**BAMs stay in scratch** (`/kaggle/temp/work/bam`) during the run, and the\n"
        "final cell of this notebook copies the 6 BAMs + .bai into `/kaggle/working/bam`\n"
        "as real files (6 BAMs fit in the 20 GB limit; 24 would not). The merge session\n"
        "needs these BAMs for featureCounts, so they must be saved before the session ends.",
    )
    set_src(cells[22], h22)

    # --- batch run cell (25): 24 samples / 4-6 h -> 6 samples / ~2.5 h ---
    c25 = src(cells[25])
    c25 = c25.replace(
        "# Run the batch loop. Long step: roughly 10-15 min per sample on 4 cores, so 24\n"
        "# samples take about 4-6 hours plus downloads. The loop checkpoints after every\n",
        "# Run the batch loop. Long step: roughly 10-15 min per sample on 4 cores, so 6\n"
        "# samples take about 2.5 hours plus downloads. The loop checkpoints after every\n",
    )
    set_src(cells[25], c25)

    # --- batch check cell (26): 24 -> 6 ---
    c26 = src(cells[26])
    c26 = c26.replace(
        "# Check the batch finished: 24 BAMs in scratch, 24 GTFs + flagstats in WORK.",
        "# Check the chunk finished: 6 BAMs in scratch, 6 GTFs + flagstats in WORK.",
    )
    c26 = c26.replace("f'{len(done)} of 24 done:'", "f'{len(done)} of 6 done:'")
    set_src(cells[26], c26)

    # --- keep cells 0-27, add BAM-copy cell, drop 28-45 ---
    kept = cells[:28]
    bam_cell = {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [
            "# CHUNK 1 ONLY: copy the 6 BAMs + .bai from scratch into $WORK/bam as REAL\n"
            "# files. The symlinks made above die with the session; the final merge\n"
            "# session needs these BAMs for featureCounts, so they must be saved.\n"
            "# 6 BAMs are about 6-12 GB total, inside the 20 GB /kaggle/working limit.\n"
            "import os, glob, shutil\n"
            "for bam in sorted(glob.glob(os.path.join(LOCAL, 'bam', '*.sorted.bam'))):\n"
            "    dst = os.path.join(WORK, 'bam', os.path.basename(bam))\n"
            "    if os.path.exists(dst) and not os.path.islink(dst):\n"
            "        continue\n"
            "    if os.path.islink(dst):\n"
            "        os.unlink(dst)\n"
            "    shutil.copy2(bam, dst)\n"
            "    bai = bam + '.bai'\n"
            "    if os.path.exists(bai):\n"
            "        shutil.copy2(bai, dst + '.bai')\n"
            "print('BAMs saved in $WORK/bam:', len(glob.glob(os.path.join(WORK, 'bam', '*.sorted.bam'))))\n"
            "!du -sh $WORK/bam\n"
        ],
    }
    kept.append(bam_cell)
    nb["cells"] = kept

    with open(OUT, "w") as fh:
        json.dump(nb, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    print(f"wrote {OUT}: {len(kept)} cells, samples {CHUNK_SAMPLES}")


if __name__ == "__main__":
    main()
