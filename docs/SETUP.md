# Day-1 setup: WSL2 machine

Run all of this on your Windows machine, inside WSL2 Ubuntu. Nothing in this
project runs on Windows directly. R and Python are NOT installed on Windows:
they come inside the mamba environments below.

## 1. WSL2 (Windows side, once)

- Install WSL2 with Ubuntu from the Microsoft Store, or `wsl --install` in
  PowerShell as Administrator.
- Move the WSL virtual disk to E: if it is not already there, so the data
  lives on the drive with free space. The project needs about 200 GB free
  at peak (see README disk table).
- Create `%USERPROFILE%\.wslconfig` with:
  ```
  [wsl2]
  memory=5GB
  processors=8
  ```
- Restart WSL (`wsl --shutdown`, then open Ubuntu again) so the limits apply.
- Confirm inside Ubuntu: `free -h` should show about 5 GB total.

## 2. Miniforge3 (inside WSL2 Ubuntu, once)

```bash
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/mambaforge
~/mambaforge/bin/mamba init bash
exec bash
```

## 3. Clone this repo and create the environments

```bash
git clone https://github.com/Arafat-bro/foxtail-te-lncrna.git ~/foxtail-te-lncrna
cd ~/foxtail-te-lncrna
mamba env create -f envs/align.yaml
mamba env create -f envs/lnc.yaml
mamba env create -f envs/rstats.yaml
```

## 4. R and Python: nothing extra to install

- R comes inside the `rstats` environment (R 4.3 with DESeq2, ggplot2 and the
  rest). Do NOT install R on Windows.
- Python comes inside the conda environments. Do NOT install Python on
  Windows.
- Activate an environment before its step, for example
  `mamba activate align` before the download, QC and alignment steps, and
  `mamba activate rstats` before the R scripts.

## 5. Start Day 1

```bash
mamba activate align
bash scripts/00_setup_refs.sh
```

This downloads the S. italica v2.2 genome and annotation, builds the HISAT2
index, and runs the Day-1 go/no-go checks (index builds under the 5 GB cap,
one pilot sample downloads, trims, aligns and produces a sorted BAM,
StringTie2 emits a GTF). If any gate fails, stop and reassess before Day 2.

Two things to confirm on first run (marked VERIFY in the scripts): the
Ensembl Plants release number and exact FTP file names in
`scripts/00_setup_refs.sh`, and the featureCounts strandedness setting in
`scripts/07_counts.sh` (check strand balance from the pilot BAM first).
