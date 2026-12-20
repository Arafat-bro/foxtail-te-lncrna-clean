#!/usr/bin/env python3
"""Build Foxtail_TE_lncRNA_Kaggle.ipynb from the Colab notebook's pipeline,
adapted for Kaggle (no Drive, /kaggle/working = 20 GB persistent, scratch wiped).
Run: python3 build_kaggle.py  -> writes Foxtail_TE_lncRNA_Kaggle.ipynb next to it.
"""
import json, os, uuid

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
OUT = os.path.join(ROOT, "notebooks", "kaggle", "Foxtail_TE_lncRNA_Kaggle.ipynb")

def md(src):
    return {"cell_type": "markdown", "id": uuid.uuid4().hex[:8], "metadata": {},
            "source": src.splitlines(keepends=True)}

def code(src):
    return {"cell_type": "code", "id": uuid.uuid4().hex[:8], "execution_count": None,
            "metadata": {}, "outputs": [], "source": src.splitlines(keepends=True)}

RUN_TABLE = r"""JG21_CK_12h_rep1	SRR34847648	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/048/SRR34847648/SRR34847648_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/048/SRR34847648/SRR34847648_2.fastq.gz	1623364081	1664474405
JG21_CK_12h_rep2	SRR34847647	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/047/SRR34847647/SRR34847647_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/047/SRR34847647/SRR34847647_2.fastq.gz	1815755999	1837306226
JG21_CK_12h_rep3	SRR34847636	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/036/SRR34847636/SRR34847636_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/036/SRR34847636/SRR34847636_2.fastq.gz	1427518789	1473034906
JG21_CK_24h_rep1	SRR34847631	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/031/SRR34847631/SRR34847631_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/031/SRR34847631/SRR34847631_2.fastq.gz	1841311865	1904424017
JG21_CK_24h_rep2	SRR34847630	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/030/SRR34847630/SRR34847630_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/030/SRR34847630/SRR34847630_2.fastq.gz	1610225313	1628886292
JG21_CK_24h_rep3	SRR34847629	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/029/SRR34847629/SRR34847629_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/029/SRR34847629/SRR34847629_2.fastq.gz	1315136379	1344632076
rdm12_CK_12h_rep1	SRR34847628	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/028/SRR34847628/SRR34847628_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/028/SRR34847628/SRR34847628_2.fastq.gz	1558162221	1591454134
rdm12_CK_12h_rep2	SRR34847627	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/027/SRR34847627/SRR34847627_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/027/SRR34847627/SRR34847627_2.fastq.gz	1583316411	1646489455
rdm12_CK_12h_rep3	SRR34847626	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/026/SRR34847626/SRR34847626_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/026/SRR34847626/SRR34847626_2.fastq.gz	1593811174	1641084804
rdm12_CK_24h_rep1	SRR34847625	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/025/SRR34847625/SRR34847625_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/025/SRR34847625/SRR34847625_2.fastq.gz	1380110126	1420494199
rdm12_CK_24h_rep2	SRR34847646	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/046/SRR34847646/SRR34847646_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/046/SRR34847646/SRR34847646_2.fastq.gz	1841458987	1916469470
rdm12_CK_24h_rep3	SRR34847645	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/045/SRR34847645/SRR34847645_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/045/SRR34847645/SRR34847645_2.fastq.gz	1467762283	1550248304
JG21_INOC_12h_rep1	SRR34847644	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/044/SRR34847644/SRR34847644_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/044/SRR34847644/SRR34847644_2.fastq.gz	1555606154	1592059031
JG21_INOC_12h_rep2	SRR34847643	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/043/SRR34847643/SRR34847643_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/043/SRR34847643/SRR34847643_2.fastq.gz	1368976356	1398856594
JG21_INOC_12h_rep3	SRR34847642	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/042/SRR34847642/SRR34847642_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/042/SRR34847642/SRR34847642_2.fastq.gz	1511550386	1577171961
JG21_INOC_24h_rep1	SRR34847641	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/041/SRR34847641/SRR34847641_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/041/SRR34847641/SRR34847641_2.fastq.gz	1765358841	1780923495
JG21_INOC_24h_rep2	SRR34847640	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/040/SRR34847640/SRR34847640_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/040/SRR34847640/SRR34847640_2.fastq.gz	1378777030	1396713850
JG21_INOC_24h_rep3	SRR34847639	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/039/SRR34847639/SRR34847639_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/039/SRR34847639/SRR34847639_2.fastq.gz	1432922881	1477805002
rdm12_INOC_12h_rep1	SRR34847638	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/038/SRR34847638/SRR34847638_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/038/SRR34847638/SRR34847638_2.fastq.gz	1422453691	1444112845
rdm12_INOC_12h_rep2	SRR34847637	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/037/SRR34847637/SRR34847637_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/037/SRR34847637/SRR34847637_2.fastq.gz	1790100068	1820868213
rdm12_INOC_12h_rep3	SRR34847635	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/035/SRR34847635/SRR34847635_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/035/SRR34847635/SRR34847635_2.fastq.gz	1434678557	1453303877
rdm12_INOC_24h_rep1	SRR34847634	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/034/SRR34847634/SRR34847634_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/034/SRR34847634/SRR34847634_2.fastq.gz	1830119683	1888856234
rdm12_INOC_24h_rep2	SRR34847633	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/033/SRR34847633/SRR34847633_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/033/SRR34847633/SRR34847633_2.fastq.gz	1505846834	1543952797
rdm12_INOC_24h_rep3	SRR34847632	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/032/SRR34847632/SRR34847632_1.fastq.gz	https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR348/032/SRR34847632/SRR34847632_2.fastq.gz	1570910542	1618124476"""

cells = []

# ---------------------------------------------------------------- title ---
cells.append(md(r"""# Foxtail millet TE-lncRNAs on Kaggle

Reanalysis of Han et al. 2026 (BMC Plant Biology, DOI 10.1186/s12870-026-08520-y):
transposable element-derived long non-coding RNAs in foxtail millet (*Setaria italica*)
panicles infected with downy mildew (*Sclerospora graminicola*). Two genotypes,
JG21 (susceptible) and rdm12 (resistant), x control/inoculated x 12 h/24 h x 3 reps = 24 libraries.

**This notebook runs the full 24-sample batch. The pilot (one sample, SRR34847648)
already passed on Google Colab on 6 Dec 2026**, so this notebook goes straight to the
full batch. Pilot numbers: alignment 96.27%, 38,732 transcripts, CPC2 noncoding 8,176,
FEELnc candidates 1,324, CPAT lncRNAs 174, TE-lncRNAs 41 (21 fully TE-derived),
library UNSTRANDED (STRANDED=0, set in Section 3).

**Kaggle limits (read this first).** A Kaggle notebook session lasts at most 12 h
(CPU: 4 cores, ~30 GB RAM). `/kaggle/working` is the only persistent directory and
holds at most **20 GB** (and roughly 500 files); it is saved as the notebook output.
Everything else (`/kaggle/temp`, `/tmp`) is scratch: larger (roughly 60-150 GB total
session disk) but **wiped when the session ends**. All 24 FASTQ files together are
76.2 GB, so they are never all on disk at once. This notebook therefore processes
samples one at a time, deletes FASTQ/trimmed reads as soon as a sample is done, keeps
BAMs in scratch for the featureCounts step, and saves only the small results (GTFs,
counts, results, figures, logs) to `/kaggle/working`. A checkpoint file (`progress.csv`)
records finished samples, so a new session resumes where the last one stopped.
**Download the outputs from `/kaggle/working` before the session ends** — BAMs are
not saved and are lost when the session ends (they can be regenerated; the count
matrix is the key output).

**CPAT model (already trained — not retrained here).** The pilot trained a Setaria
CPAT model (`setaria_cpat_model`). Its files must be attached as a Kaggle dataset
(see the README and Section 0): `setaria_cpat_model.logit.RData` and
`setaria_hexamer.tsv`. The notebook verifies they are present before starting.

**Annotation caveat.** The reference genome and annotation come from NCBI Datasets
(GCF_000263155.2). The genome sequence is the same underlying assembly as the paper's
Phytozome v2.2, so alignment is fine, but the NCBI annotation uses **NCBI gene IDs**,
not the paper's Phytozome Seita IDs. For the final paper, swap in the Phytozome v2.2
GTF (Seita IDs) — Section 2 downloads the Phytozome gene GFF and builds that GTF;
set `REFGTF` to it before the batch if you want Seita IDs throughout. The TE track is
the Phytozome RepeatMasker track (`te_phytozome.bed`, 233,377 intervals) from the
NERSC mirror, the same track used in the pilot.
"""))

# ---------------------------------------------------------------- setup ---
cells.append(md(r"""## 0. Setup: paths, input dataset (CPAT model), clone the repo, write the run table

No Google Drive on Kaggle. Persistent files live in `/kaggle/working` (`WORK`);
transient files (FASTQ, trimmed reads, BAMs) live in scratch (`/kaggle/temp/work`,
`LOCAL`). The CPAT model files come from the attached Kaggle dataset (see the README
for how to make it). The repo is cloned into `/kaggle/working/repo` so its scripts
survive a session restart.
"""))

cells.append(code(r"""import os, glob, shutil

WORK = '/kaggle/working'
SCRATCH = '/kaggle/temp'
LOCAL = os.path.join(SCRATCH, 'work')
REPO = os.path.join(WORK, 'repo')
os.environ['WORK'] = WORK
os.environ['LOCAL'] = LOCAL
os.environ['REPO'] = REPO

for d in ['refs', 'bam', 'assembly', 'lncrna', 'te', 'counts', 'results',
          'figures', 'logs', 'pilot', 'config', 'cpat']:
    os.makedirs(os.path.join(WORK, d), exist_ok=True)
for d in ['raw', 'trimmed', 'bam']:
    os.makedirs(os.path.join(LOCAL, d), exist_ok=True)

# --- CPAT model files: find them in the attached Kaggle dataset ---
# The dataset is mounted under /kaggle/input/<dataset-slug>/ or (current Kaggle)
# /kaggle/input/datasets/<owner>/<dataset-slug>/. Auto-detect it by looking for
# setaria_cpat_model.logit.RData. If it is not found, STOP here and attach the
# dataset (see README: make the 'foxtail-cpat-model' dataset from the pilot
# files on Google Drive, then Add data in this notebook).
hits = glob.glob('/kaggle/input/*/setaria_cpat_model.logit.RData')
if not hits:
    hits = glob.glob('/kaggle/input/datasets/*/*/setaria_cpat_model.logit.RData')
if not hits:
    raise SystemExit('CPAT MODEL NOT FOUND under /kaggle/input. Attach the dataset '
                     'containing setaria_cpat_model.logit.RData and '
                     'setaria_hexamer.tsv (see README), then re-run this cell.')
INPUT_DIR = os.path.dirname(hits[0])
print('Input dataset dir:', INPUT_DIR)
for fname in ['setaria_cpat_model.logit.RData', 'setaria_hexamer.tsv',
              'setaria_cpat_model.feature.xls']:
    src = os.path.join(INPUT_DIR, fname)
    if os.path.exists(src):
        shutil.copy(src, os.path.join(WORK, 'cpat', fname))
        print('copied', fname, os.path.getsize(os.path.join(WORK, 'cpat', fname)), 'bytes')
    else:
        print('NOTE: optional file not in dataset:', fname)
assert os.path.exists(os.path.join(WORK, 'cpat', 'setaria_cpat_model.logit.RData'))
assert os.path.exists(os.path.join(WORK, 'cpat', 'setaria_hexamer.tsv'))
print('CPAT model files ready in', os.path.join(WORK, 'cpat'))
print('WORK =', WORK)
print('LOCAL (scratch) =', LOCAL)
print('REPO =', REPO)
"""))

cells.append(code(r"""# Clone the project repo into /kaggle/working (or pull the latest version).
# NOTE: the repo's default branch is master (README only); all files live on main,
# so clone -b main explicitly. If a stale master clone is present, remove it first.
import os, shutil
if not os.path.exists(os.path.join(REPO, 'config', 'samples.csv')):
    if os.path.exists(REPO):
        shutil.rmtree(REPO)
    !git clone -b main https://github.com/Arafat-bro/foxtail-te-lncrna-clean.git $REPO
else:
    print('repo already present, pulling latest')
    %cd $REPO
    !git pull --ff-only
    %cd /kaggle/working
"""))

cells.append(code(r"""# Write the run table: sample_id, SRR accession, the two ENA FASTQ URLs, byte sizes.
# URLs are direct ENA links (no SRA prefetch/fasterq-dump on Kaggle either).
run_table = '''""" + RUN_TABLE + r"""'''
with open(os.path.join(WORK, 'config', 'run_table.tsv'), 'w') as fh:
    fh.write(run_table + '\n')
print('run_table.tsv written:', len(run_table.splitlines()), 'samples')
print(open(os.path.join(WORK, 'config', 'run_table.tsv')).readline().strip())
"""))

cells.append(code(r"""# Check RAM and disk before starting. /kaggle/working is the persistent 20 GB
# output directory; /kaggle/temp is the larger scratch space (wiped at session
# end). If scratch shows very little free space, stop and check the session.
!free -h
!df -h /kaggle/working
!df -h /kaggle/temp
!df -h /tmp
"""))

# ------------------------------------------------------------- install ---
cells.append(md(r"""## 1. Install tools with Miniforge3

Four environments, matching the pilot's working setup on Colab. **FEELnc and CPAT
get their own envs on purpose:** FEELnc's old stack (libzlib 1.2.11, perl-bioperl)
makes mamba remove hisat2, samtools, CPC2, PLEK and multiqc if it shares an env,
and CPAT was kept separate in the pilot too. The R environment comes from the repo's
`envs/rstats.yaml`, but **v4 change (6 Dec 2026): it is NOT installed here.**
In v3 the R env install hung for 7+ h and the batch loop never started, so it is
installed just before DESeq2 (Section 4), after the batch outputs are saved, with a
90-minute timeout and a guard. Miniforge and all envs live in scratch (`/kaggle/temp`) — do NOT
put conda envs in `/kaggle/working`, they have far too many files for its ~500-file
cap, and they are rebuilt each session anyway. Run these cells once per session;
solving can take 10-25 min per env.
"""))

cells.append(code(r"""# Install Miniforge3 into scratch (once per session).
!if [ ! -x /kaggle/temp/mambaforge/bin/mamba ]; then curl -L -o /tmp/mambaforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh && bash /tmp/mambaforge.sh -b -p /kaggle/temp/mambaforge && rm /tmp/mambaforge.sh; fi
!/kaggle/temp/mambaforge/bin/mamba --version
"""))

cells.append(code(r"""# Core env: alignment, assembly, counting, CPC2, PLEK.
!/kaggle/temp/mambaforge/bin/mamba create -y -n foxtail-core -c conda-forge -c bioconda python=3.11 fastp=0.23.2 hisat2=2.2.1 samtools stringtie gffcompare gffread subread=2.0.3 bedtools multiqc cpc2 plek
!/kaggle/temp/mambaforge/envs/foxtail-core/bin/hisat2 --version
!/kaggle/temp/mambaforge/envs/foxtail-core/bin/fastp --version
!/kaggle/temp/mambaforge/envs/foxtail-core/bin/samtools --version | head -n 2
"""))

cells.append(code(r"""# FEELnc in its own env (see the note above — do not merge it into foxtail-core).
!/kaggle/temp/mambaforge/bin/mamba create -y -n foxtail-feelnc -c conda-forge -c bioconda feelnc
!ls /kaggle/temp/mambaforge/envs/foxtail-feelnc/bin/ | grep -i feelnc
"""))

cells.append(code(r"""# CPAT in its own env, as in the pilot (pilot used 3.0.5).
# If the 3.0.5 pin fails to solve, re-run with plain `cpat` and check the version.
!/kaggle/temp/mambaforge/bin/mamba create -y -n foxtail-cpat -c conda-forge -c bioconda cpat=3.0.5
!/kaggle/temp/mambaforge/envs/foxtail-cpat/bin/cpat.py --help 2>&1 | head -n 8
"""))

cells.append(code(r"""# R env (foxtail-rstats) is NOT installed here any more (v4 fix, 6 Dec 2026).
# In v3 the R env install hung for 7+ h (package list printed, then no
# "Transaction starting" and no output) and the batch loop never started, so
# 0 of 24 samples were done. The R env is only needed for DESeq2 and the
# figures, so it is installed just before DESeq2 (Section 4, after the batch
# loop, TE overlap and counting), with a 90-minute timeout and a guard: if the
# install fails or times out, DESeq2/figures are skipped and the batch outputs
# are still saved.
print('foxtail-rstats install deferred to just before DESeq2 (Section 4).')
"""))

cells.append(code(r"""# Put the env bins on PATH for the rest of the notebook (bare tool names
# in the repo scripts resolve to these). Prepend in reverse priority order so
# foxtail-core ends up first — its python 3.11 is the one the repo scripts'
# `python3` calls should use (FEELnc's env carries an old python).
# (v4: foxtail-rstats is not installed yet at this point; the install cell
# just before DESeq2 prepends its bin when it is ready.)
import os
MAMBA = '/kaggle/temp/mambaforge/envs'
for env in ['foxtail-cpat', 'foxtail-feelnc', 'foxtail-core']:
    os.environ['PATH'] = os.path.join(MAMBA, env, 'bin') + ':' + os.environ['PATH']
print(os.environ['PATH'].split(':')[:3])
"""))

cells.append(code(r"""# (v4: Rscript is NOT checked here — foxtail-rstats is installed just before
# DESeq2. This cell checks only the tools the batch loop needs.)
!which hisat2 fastp samtools stringtie gffread gffcompare bedtools featureCounts CPC2.py FEELnc_filter.pl cpat.py
!hisat2 --version 2>&1 | head -n 1
!featureCounts -v 2>&1 | head -n 2
!python3 --version
"""))

# ----------------------------------------------------------- reference ---
cells.append(md(r"""## 2. Reference genome and annotation (NCBI Datasets + NERSC Phytozome mirror)

Genome + annotation come from NCBI Datasets (accession GCF_000263155.2, 136 MB zip).
The FASTA is copied to `Setaria_italica.v2.2.fa` and the GFF is converted to
`Setaria_italica.v2.2.gtf` so the repo scripts work unchanged. The TE track is
`te_phytozome.bed`, built from Phytozome's RepeatMasker annotation
(`Sitalica_312_v2.2.repeatmasked_assembly_v2.gff3.gz`, 233,377 repeat features), with scaffold
names mapped to NCBI RefSeq accessions via the NCBI sequence report. **Verified 5 Dec 2026:
the NCBI GFF has NO repeat features at all (the 12,647 lines containing the word "repeat" are
ankyrin-repeat proteins, not transposable elements), and the Ensembl Plants GFF3 has none either,
so the old `te_ncbi.bed` route is dead. Phytozome itself is down since 9 Nov 2026, but its public
files are mirrored at NERSC (portal.nersc.gov/cfs/plant/phytozome_bundle/Sitalica/), no account
needed. The same bundle also has the Phytozome gene GFF (`Sitalica_312_v2.2.gene.gff3.gz`) with
Seita IDs, so the final run's Seita-ID annotation can come from there too, no Phytozome account.**

**For the final paper (Phytozome v2.2 GTF with Seita IDs):** the cell below downloads the
Phytozome gene GFF, maps its scaffold names to the NCBI RefSeq accessions (the same mapping
used for the TE track), and converts it to `refs/phytozome/Sitalica_312_v2.2.gene.gtf`.
The pipeline below uses the NCBI GTF (as the pilot did). To run everything with Seita IDs,
set `REFGTF` to that Phytozome GTF before Section 3 — its chromosome names are the NCBI
RefSeq accessions, so it matches the genome FASTA.
"""))

cells.append(code(r"""# Download the NCBI Datasets zip (genome FASTA + GFF + sequence report) and unzip it.
import os, glob
!mkdir -p $WORK/refs/ncbi && cd $WORK/refs/ncbi && if [ ! -s GCF_000263155.2.zip ]; then wget -c "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCF_000263155.2/download?include_annotation_type=GENOME_FASTA,GENOME_GFF,SEQUENCE_REPORT&filename=GCF_000263155.2.zip" -O GCF_000263155.2.zip; fi
!cd $WORK/refs/ncbi && unzip -o -q GCF_000263155.2.zip && find . -name '*.fna' -o -name '*.gff' | head
"""))

cells.append(code(r"""# Locate the genome FASTA and the GFF, copy them to the standard names.
import os, glob, shutil
ncbi = os.path.join(WORK, 'refs', 'ncbi')
fna = glob.glob(os.path.join(ncbi, '**', '*_genomic.fna'), recursive=True)
gff = glob.glob(os.path.join(ncbi, '**', 'genomic.gff'), recursive=True)
assert len(fna) == 1, fna
assert len(gff) == 1, gff
print('FASTA:', fna[0])
print('GFF:', gff[0])
shutil.copy(fna[0], os.path.join(WORK, 'refs', 'Setaria_italica.v2.2.fa'))
shutil.copy(gff[0], os.path.join(WORK, 'refs', 'Setaria_italica.v2.2.gff'))
print('copied to refs/Setaria_italica.v2.2.fa and refs/Setaria_italica.v2.2.gff')
"""))

cells.append(code(r"""# Convert the NCBI GFF3 to GTF with gffread.
# The NCBI GFF uses "?" as the strand for the trans-spliced chloroplast rps12
# mRNA, which gffread rejects (it aborts and writes an empty GTF). Replace "?"
# with "." (unknown strand) in column 7 first; the original GFF is kept.
!awk -F'\t' 'BEGIN {OFS="\t"} $7 == "?" {$7 = "."} {print}' $WORK/refs/Setaria_italica.v2.2.gff > $WORK/refs/Setaria_italica.v2.2.clean.gff
!gffread -T -o $WORK/refs/Setaria_italica.v2.2.gtf $WORK/refs/Setaria_italica.v2.2.clean.gff
!grep -c $'\ttranscript\t' $WORK/refs/Setaria_italica.v2.2.gtf
!grep -c $'\tgene\t' $WORK/refs/Setaria_italica.v2.2.gtf
"""))

cells.append(code(r"""# TE track from Phytozome (RepeatMasker), NOT from the NCBI GFF.
# The NCBI GFF has no repeat features (verified 5 Dec 2026), and the Ensembl
# Plants GFF3 has none either. Phytozome itself is down since 9 Nov 2026, but
# its public files are mirrored at NERSC (no account needed):
#   Sitalica_312_v2.2.repeatmasked_assembly_v2.gff3.gz  (233,377 repeat features)
# The repeat GFF uses Phytozome scaffold names (scaffold_1, ...); the NCBI
# FASTA/GFF use RefSeq accessions (NC_028450.1, ...). Map them with the NCBI
# sequence report (already in the NCBI zip, SEQUENCE_REPORT).
!wget -c "https://portal.nersc.gov/cfs/plant/phytozome_bundle/Sitalica/Sitalica_312_v2.2.repeatmasked_assembly_v2.gff3.gz" -O $WORK/refs/Sitalica_312_v2.2.repeatmasked_assembly_v2.gff3.gz
import os, json, gzip, re, glob
rep = glob.glob(os.path.join(WORK, 'refs', 'ncbi', '**', 'sequence_report.jsonl'), recursive=True)
assert len(rep) == 1, rep
mapping = {}
for line in open(rep[0]):
    if not line.strip():
        continue
    r = json.loads(line)
    if r.get('sequenceName') and r.get('refseqAccession'):
        mapping[r['sequenceName']] = r['refseqAccession']
print('scaffold -> NC mapping entries:', len(mapping))
n_in = n_out = n_unmapped = 0
with gzip.open(os.path.join(WORK, 'refs', 'Sitalica_312_v2.2.repeatmasked_assembly_v2.gff3.gz'), 'rt') as fin, open(os.path.join(WORK, 'refs', 'te_phytozome.bed'), 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            continue
        q = line.rstrip('\n').split('\t')
        if len(q) < 9:
            continue
        n_in += 1
        nc = mapping.get(q[0])
        if not nc:
            n_unmapped += 1
            continue
        m = re.search(r'Name=([^;]+)', q[8]) or re.search(r'ID=([^;]+)', q[8])
        name = m.group(1) if m else q[2]
        fout.write(f"{nc}\t{int(q[3]) - 1}\t{q[4]}\t{name}\t.\t{q[6]}\n")
        n_out += 1
print('repeat features in:', n_in)
print('TE BED intervals written to te_phytozome.bed:', n_out)
print('unmapped:', n_unmapped)
"""))

cells.append(code(r"""# Phytozome gene GFF (Seita IDs) from the same NERSC mirror — for the final paper.
# Same scaffold -> RefSeq mapping as the TE track, so the resulting GTF matches
# the NCBI genome FASTA chromosome names and can be used as REFGTF.
!mkdir -p $WORK/refs/phytozome && wget -c "https://portal.nersc.gov/cfs/plant/phytozome_bundle/Sitalica/Sitalica_312_v2.2.gene.gff3.gz" -O $WORK/refs/phytozome/Sitalica_312_v2.2.gene.gff3.gz
import os, json, gzip, glob
rep = glob.glob(os.path.join(WORK, 'refs', 'ncbi', '**', 'sequence_report.jsonl'), recursive=True)
assert len(rep) == 1, rep
mapping = {}
for line in open(rep[0]):
    if not line.strip():
        continue
    r = json.loads(line)
    if r.get('sequenceName') and r.get('refseqAccession'):
        mapping[r['sequenceName']] = r['refseqAccession']
n_in = n_out = n_unmapped = 0
with gzip.open(os.path.join(WORK, 'refs', 'phytozome', 'Sitalica_312_v2.2.gene.gff3.gz'), 'rt') as fin, open(os.path.join(WORK, 'refs', 'phytozome', 'Sitalica_312_v2.2.gene.mapped.gff3'), 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            fout.write(line)
            continue
        q = line.rstrip('\n').split('\t')
        if len(q) < 9:
            continue
        n_in += 1
        nc = mapping.get(q[0])
        if not nc:
            n_unmapped += 1
            continue
        q[0] = nc
        fout.write('\t'.join(q) + '\n')
        n_out += 1
print('gene features in:', n_in, '| mapped:', n_out, '| unmapped:', n_unmapped)
!gffread -T -o $WORK/refs/phytozome/Sitalica_312_v2.2.gene.gtf $WORK/refs/phytozome/Sitalica_312_v2.2.gene.mapped.gff3
!grep -c $'\ttranscript\t' $WORK/refs/phytozome/Sitalica_312_v2.2.gene.gtf
print('Phytozome GTF (Seita IDs, NCBI chromosome names) ready at refs/phytozome/Sitalica_312_v2.2.gene.gtf')
print('The pipeline below uses the NCBI GTF. To switch to Seita IDs, set REFGTF to that file before Section 3.')
"""))

cells.append(code(r"""# Build the HISAT2 index (4 threads; about 4-6 GB RAM, fine on the 30 GB Kaggle CPU).
# This is the go/no-go gate 1. The index is saved in $WORK/refs, so a resume
# session does not rebuild it.
!hisat2-build -p 4 $WORK/refs/Setaria_italica.v2.2.fa $WORK/refs/Setaria_italica.v2.2
!ls -lh $WORK/refs/Setaria_italica.v2.2.*.ht2
"""))

cells.append(code(r"""# Go/no-go checks: index files exist, genome and GTF are non-trivial, TE track
# and CPAT model files are present, and /kaggle/working is well under 20 GB.
import os
idx = [os.path.join(WORK, 'refs', f'Setaria_italica.v2.2.{i}.ht2') for i in range(1, 9)]
print('index files present:', sum(os.path.exists(p) for p in idx), 'of 8')
print('genome FASTA bytes:', os.path.getsize(os.path.join(WORK, 'refs', 'Setaria_italica.v2.2.fa')))
print('GTF bytes:', os.path.getsize(os.path.join(WORK, 'refs', 'Setaria_italica.v2.2.gtf')))
print('TE BED intervals:', sum(1 for _ in open(os.path.join(WORK, 'refs', 'te_phytozome.bed'))))
print('Phytozome GTF (Seita IDs) bytes:', os.path.getsize(os.path.join(WORK, 'refs', 'phytozome', 'Sitalica_312_v2.2.gene.gtf')))
print('CPAT model bytes:', os.path.getsize(os.path.join(WORK, 'cpat', 'setaria_cpat_model.logit.RData')))
print('CPAT hexamer bytes:', os.path.getsize(os.path.join(WORK, 'cpat', 'setaria_hexamer.tsv')))
!du -sh $WORK
!df -h /kaggle/working | tail -n 1
!df -h /kaggle/temp | tail -n 1
"""))

# ------------------------------------------------------------- batch ---
cells.append(md(r"""## 3. Full batch: all 24 samples (pilot already passed on Colab)

The batch loop processes samples one at a time: download one FASTQ pair to scratch,
trim, align, assemble, save the per-sample GTF and flagstat to `/kaggle/working`, then
delete the FASTQ and trimmed reads. **BAMs stay in scratch** (`/kaggle/temp/work/bam`)
because 24 BAMs do not fit in the 20 GB `/kaggle/working` — they are needed for the
featureCounts step later in this same session, and are lost when the session ends
(the count matrix is the output that matters). A checkpoint file (`progress.csv`) in
`/kaggle/working` records finished samples, so a new session resumes: a sample whose
GTF is saved but whose BAM is gone is re-aligned only (download, trim, align);
assembly is not repeated.

**Strandedness is already settled (see the next cell): STRANDED = 0.**
"""))

cells.append(code(r"""# Strandedness is SETTLED by the pilot test (Colab, 6 Dec 2026): the library is
# UNSTRANDED. featureCounts -s 0 gave 12,783 assigned reads; -s 1 gave 6,457 and
# -s 2 gave 6,328 (s=1 + s=2 = 12,785, i.e. the same reads counted twice). Do NOT
# use the notebook default 2.
STRANDED = 0
print('STRANDED =', STRANDED, '(featureCounts -s flag for the full run; pilot evidence: unstranded)')
"""))

BATCH_SCRIPT = r"""#!/usr/bin/env bash
# Batch loop for the foxtail TE-lncRNA project on Kaggle.
# Processes samples one at a time from $WORK/config/run_table.tsv.
# BAMs stay in scratch ($LOCAL/bam) for the featureCounts step; per-sample GTFs
# and flagstats go to $WORK (persistent). FASTQ + trimmed reads are deleted
# after each sample. Checkpoint: $WORK/progress.csv records samples whose
# assembly GTF is saved. Resume: a sample with a saved GTF but a missing BAM
# is re-aligned only (download, trim, align); assembly is not repeated.
set -u
export PATH=/kaggle/temp/mambaforge/envs/foxtail-core/bin:$PATH
WORK="${WORK:-/kaggle/working}"
LOCAL="${LOCAL:-/kaggle/temp/work}"
TABLE="$WORK/config/run_table.tsv"
PROGRESS="$WORK/progress.csv"
REF="$WORK/refs/Setaria_italica.v2.2"
REFGTF="$WORK/refs/Setaria_italica.v2.2.gtf"
mkdir -p "$WORK/bam" "$WORK/assembly" "$LOCAL/raw" "$LOCAL/trimmed" "$LOCAL/bam"
touch "$PROGRESS"

scratch_free_gb() {
  df --output=avail -BG "$LOCAL" 2>/dev/null | tail -n 1 | tr -dc '0-9'
}

download_sample() {
  local sample_id="$1" srr="$2" url1="$3" url2="$4"
  for url in "$url1" "$url2"; do
    local ok=0
    for i in 1 2 3; do
      if wget -c "$url" -P "$LOCAL/raw"; then ok=1; break; else sleep 10; fi
    done
    if [[ "$ok" -eq 0 ]]; then echo "DOWNLOAD FAILED $sample_id $url"; return 1; fi
  done
  return 0
}

align_sample() {
  local sample_id="$1" srr="$2"
  fastp -i "$LOCAL/raw/${srr}_1.fastq.gz" -I "$LOCAL/raw/${srr}_2.fastq.gz" \
    -o "$LOCAL/trimmed/${sample_id}_1.trim.fq.gz" -O "$LOCAL/trimmed/${sample_id}_2.trim.fq.gz" \
    --length_required 50 -w 4 \
    -j "$WORK/logs/${sample_id}.fastp.json" -h "$WORK/logs/${sample_id}.fastp.html" || return 1
  hisat2 --mm --no-softclip -p 4 -x "$REF" \
    -1 "$LOCAL/trimmed/${sample_id}_1.trim.fq.gz" -2 "$LOCAL/trimmed/${sample_id}_2.trim.fq.gz" \
    -S "$LOCAL/${sample_id}.sam" || return 1
  samtools sort -m 2G -@ 4 -o "$LOCAL/bam/${sample_id}.sorted.bam" "$LOCAL/${sample_id}.sam" || return 1
  samtools index "$LOCAL/bam/${sample_id}.sorted.bam" || return 1
  rm -f "$LOCAL/${sample_id}.sam"
  samtools flagstat "$LOCAL/bam/${sample_id}.sorted.bam" > "$WORK/bam/${sample_id}.flagstat.txt"
  return 0
}

process_sample() {
  local sample_id="$1" srr="$2" url1="$3" url2="$4"
  echo "=== $sample_id ($srr) ==="
  local gtf="$WORK/assembly/${sample_id}.gtf"
  local bam="$LOCAL/bam/${sample_id}.sorted.bam"
  if [[ -s "$gtf" && -s "$bam" ]]; then
    echo "SKIP $sample_id: GTF and BAM already present."
    return 0
  fi
  if [[ -s "$gtf" ]]; then
    echo "$sample_id: GTF present, BAM missing — re-aligning only."
    if ! download_sample "$sample_id" "$srr" "$url1" "$url2"; then echo "$sample_id,failed" >> "$PROGRESS"; return 1; fi
    if ! align_sample "$sample_id" "$srr"; then echo "$sample_id,failed" >> "$PROGRESS"; return 1; fi
  else
    if ! download_sample "$sample_id" "$srr" "$url1" "$url2"; then echo "$sample_id,failed" >> "$PROGRESS"; return 1; fi
    if ! align_sample "$sample_id" "$srr"; then echo "$sample_id,failed" >> "$PROGRESS"; return 1; fi
    echo "StringTie2 $sample_id..."
    stringtie -p 4 -G "$REFGTF" -o "$gtf" "$bam" || { echo "$sample_id,failed" >> "$PROGRESS"; return 1; }
    echo "$sample_id,done" >> "$PROGRESS"
  fi
  # Clean up transient files for this sample (the BAM stays in scratch for featureCounts).
  rm -f "$LOCAL/raw/${srr}_1.fastq.gz" "$LOCAL/raw/${srr}_2.fastq.gz"
  rm -f "$LOCAL/trimmed/${sample_id}_1.trim.fq.gz" "$LOCAL/trimmed/${sample_id}_2.trim.fq.gz"
  echo "DONE $sample_id"
  return 0
}

mapfile -t LINES < "$TABLE"
for line in "${LINES[@]}"; do
  IFS=$'\t' read -r sample_id srr url1 url2 b1 b2 <<< "$line"
  # Disk guard: stop cleanly if scratch falls below 10 GB free.
  FREE="$(scratch_free_gb)"
  if [[ -n "$FREE" && "$FREE" -lt 10 ]]; then
    echo "STOPPING: scratch free space is ${FREE} GB (< 10 GB). Free space or resume in a new session."
    break
  fi
  if ! process_sample "$sample_id" "$srr" "$url1" "$url2"; then
    echo "FAILED $sample_id, continuing with the next sample."
  fi
  df -h "$LOCAL" | tail -n 1
  df -h "$WORK" | tail -n 1
done
echo "=== Batch loop finished ==="
echo "Finished samples: $(grep -c ',done$' "$PROGRESS" 2>/dev/null || echo 0) of ${#LINES[@]}"
echo "BAMs in scratch: $(ls "$LOCAL"/bam/*.sorted.bam 2>/dev/null | wc -l)"
"""

cells.append(code("%%writefile /kaggle/temp/work/run_batch_kaggle.sh\n" + BATCH_SCRIPT))

cells.append(code(r"""# Run the batch loop. Long step: roughly 10-15 min per sample on 4 cores, so 24
# samples take about 4-6 hours plus downloads. The loop checkpoints after every
# sample in $WORK/progress.csv, so re-running this cell resumes cleanly
# (samples with a saved GTF are re-aligned only if their BAM is missing).
!bash /kaggle/temp/work/run_batch_kaggle.sh
"""))

cells.append(code(r"""# Check the batch finished: 24 BAMs in scratch, 24 GTFs + flagstats in WORK.
# Also symlink the scratch BAMs into $WORK/bam so the repo scripts (04, 07),
# which expect BAMs under $WORK/bam, can find them. The symlinks are tiny; the
# BAM data stays in scratch and is NOT part of the saved output.
import os, glob
bams = sorted(glob.glob(os.path.join(LOCAL, 'bam', '*.sorted.bam')))
gtfs = sorted(glob.glob(os.path.join(WORK, 'assembly', '*.gtf')))
print('BAMs in scratch:', len(bams), '| per-sample GTFs in WORK:', len(gtfs))
prog = os.path.join(WORK, 'progress.csv')
done = [l.split(',')[0] for l in open(prog) if l.strip().endswith(',done')] if os.path.exists(prog) else []
print(f'{len(done)} of 24 done:', ', '.join(done) if done else 'none yet')
for bam in bams:
    link = os.path.join(WORK, 'bam', os.path.basename(bam))
    if not os.path.exists(link):
        os.symlink(bam, link)
    bai = bam + '.bai'
    linkbai = link + '.bai'
    if os.path.exists(bai) and not os.path.exists(linkbai):
        os.symlink(bai, linkbai)
print('BAM symlinks in $WORK/bam:', len(glob.glob(os.path.join(WORK, 'bam', '*.sorted.bam'))))
"""))

cells.append(code(r"""!for f in $WORK/bam/*.flagstat.txt; do echo -n "$(basename $f .flagstat.txt): "; head -n 1 "$f"; done
"""))

cells.append(code(r"""# Merge the per-sample assemblies and compare against the reference annotation.
# (Repo script 04; per-sample GTFs already exist, so it only merges + runs gffcompare.)
!FOXTAIL_ROOT=$WORK bash $REPO/scripts/04_assemble.sh
!grep -c $'\ttranscript\t' $WORK/assembly/merged.gtf
"""))

# ------------------------------------------- lncRNA classification (CPAT) ---
cells.append(md(r"""## 4. lncRNA classification with CPAT (replaces FEELnc codpot)

The pilot replaced FEELnc `codpot` with CPAT: codpot ran 3 h 51 min on the pilot
sample and never finished, while CPAT runs in minutes. The flow here is the pilot's
flow, on the merged assembly:

1. **CPC2** coding-potential filter on the merged transcripts -> noncoding IDs.
2. **FEELnc_filter** (fast) on the merged assembly -> FEELnc candidate GTF.
3. **Intersect** CPC2-noncoding with FEELnc candidates -> the candidate set,
   saved as `lncrna/lncrna_cpc2_feelnc.gtf`. **This broader set is kept as an
   output** (it is the 1,324-transcript set in the pilot), not discarded.
4. **CPAT** with the already-trained pilot model (`setaria_cpat_model`, cutoff
   0.364, transcripts with no ORF included) -> the conservative CPAT set,
   `lncrna/lncrna.gtf` (174 transcripts in the pilot).

**CPAT weakness — read this.** The trained model separates weakly (best Youden
index 0.34 on training data; at the 0.364 cutoff, specificity 0.004; the noncoding
control was only 8/189 noncoding at 0.364, median coding_prob 0.67). CPAT is far
stricter than CPC2 here, so the CPAT set is a **conservative** subset and is **not**
a replacement for the broader CPC2/FEELnc set. Both sets are carried through TE
overlap and counting below, so the paper can report and compare both.

**R environment note (v4).** The R environment (`foxtail-rstats`, DESeq2 and the figure packages) is installed just before DESeq2 below, not in Section 1: in v3 its install hung for 7+ h and the batch never started. It has a 90-minute timeout and a guard, so if it fails the batch outputs are still saved.
"""))

cells.append(code(r"""# Extract transcript sequences from the merged assembly, then CPC2.
!gffread -w $WORK/lncrna/merged_transcripts.fa -g $WORK/refs/Setaria_italica.v2.2.fa $WORK/assembly/merged.gtf
!CPC2.py -i $WORK/lncrna/merged_transcripts.fa -o $WORK/lncrna/cpc2_output
!awk -F'\t' 'NR > 1 && $7 == "noncoding" {print $1}' $WORK/lncrna/cpc2_output.txt > $WORK/lncrna/noncoding_ids.txt
!echo "CPC2 noncoding transcripts:"; wc -l < $WORK/lncrna/noncoding_ids.txt
"""))

cells.append(code(r"""# FEELnc filter on the merged assembly (fast). FEELnc_codpot.pl is NOT run here:
# the pilot replaced it with CPAT (codpot ran 3 h 51 min and never finished).
!FEELnc_filter.pl -i $WORK/assembly/merged.gtf -a $WORK/refs/Setaria_italica.v2.2.gtf > $WORK/lncrna/feelnc_candidate.gtf
!grep -c $'\ttranscript\t' $WORK/lncrna/feelnc_candidate.gtf
"""))

cells.append(code(r"""# Intersect CPC2-noncoding with FEELnc candidates -> the BROADER candidate set.
# This is the 1,324-transcript set in the pilot. Keep it as an output.
import os
merged_gtf = os.path.join(WORK, 'assembly', 'merged.gtf')
noncoding_ids = os.path.join(WORK, 'lncrna', 'noncoding_ids.txt')
cand_gtf = os.path.join(WORK, 'lncrna', 'feelnc_candidate.gtf')
out_gtf = os.path.join(WORK, 'lncrna', 'lncrna_cpc2_feelnc.gtf')
ids_out = os.path.join(WORK, 'lncrna', 'candidate_ids.txt')
noncoding = set(l.strip() for l in open(noncoding_ids) if l.strip())
feelnc_ids = set()
with open(cand_gtf) as fh:
    for line in fh:
        if line.startswith('#'):
            continue
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 9:
            continue
        for item in fields[8].split(';'):
            item = item.strip()
            if item.startswith('transcript_id'):
                feelnc_ids.add(item.split('"')[1])
                break
keep = noncoding & feelnc_ids
print('CPC2 noncoding:', len(noncoding), '| FEELnc candidates:', len(feelnc_ids), '| overlap (broader set):', len(keep))
with open(ids_out, 'w') as fout:
    for tid in sorted(keep):
        fout.write(tid + '\n')
with open(merged_gtf) as fin, open(out_gtf, 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            continue
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 9:
            continue
        tid = None
        for item in fields[8].split(';'):
            item = item.strip()
            if item.startswith('transcript_id'):
                tid = item.split('"')[1]
                break
        if tid is not None and tid in keep:
            fout.write(line)
print('broader lncRNA GTF written:', out_gtf)
"""))

cells.append(code(r"""# Candidate FASTA for CPAT (extract the broader candidate set with gffread).
!gffread -w $WORK/lncrna/candidates.fa -g $WORK/refs/Setaria_italica.v2.2.fa $WORK/lncrna/lncrna_cpc2_feelnc.gtf
!grep -c '^>' $WORK/lncrna/candidates.fa
"""))

cells.append(code(r"""# CPAT run on the candidate FASTA with the already-trained pilot model.
# --best-orf l (longest ORF), as in the pilot. The default --best-orf p gave
# essentially the same result in the pilot, so the ORF choice does not drive it.
!cpat.py --best-orf l -g $WORK/lncrna/candidates.fa -d $WORK/cpat/setaria_cpat_model.logit.RData -x $WORK/cpat/setaria_hexamer.tsv -o $WORK/lncrna/cpat_candidates
!ls -lh $WORK/lncrna/cpat_candidates*
"""))

cells.append(code(r"""# CPAT intersect: coding_prob < 0.364 OR no ORF, intersected with the candidate set.
# NOTE (pilot fix): CPAT's best.tsv ID is an ORF ID such as STRG.49.1_ORF_1, so the
# _ORF_ suffix must be stripped to recover the transcript ID before intersecting.
import os, re
lnc = os.path.join(WORK, 'lncrna')
best_tsv = os.path.join(lnc, 'cpat_candidates_l.ORF_prob.best.tsv')
noorf_txt = os.path.join(lnc, 'cpat_candidates_l.no_ORF.txt')
cands = set(l.strip() for l in open(os.path.join(lnc, 'candidate_ids.txt')) if l.strip())
cpat_ids = set()
with open(best_tsv) as fh:
    header = fh.readline().rstrip('\n').split('\t')
    try:
        prob_col = next(i for i, h in enumerate(header) if h.strip().lower() == 'coding_prob')
    except StopIteration:
        prob_col = len(header) - 1
    for line in fh:
        parts = line.rstrip('\n').split('\t')
        if len(parts) <= prob_col:
            continue
        try:
            prob = float(parts[prob_col])
        except ValueError:
            continue
        if prob < 0.364:
            tid = re.sub(r'_ORF_\d+$', '', parts[0].strip())
            cpat_ids.add(tid)
noorf = set(l.strip() for l in open(noorf_txt) if l.strip())
keep = (cpat_ids | noorf) & cands
print('CPAT coding_prob < 0.364:', len(cpat_ids), '| no-ORF:', len(noorf),
      '| candidates:', len(cands), '| CPAT lncRNAs (conservative set):', len(keep))
merged_gtf = os.path.join(WORK, 'assembly', 'merged.gtf')
out_gtf = os.path.join(lnc, 'lncrna.gtf')
with open(merged_gtf) as fin, open(out_gtf, 'w') as fout:
    for line in fin:
        if line.startswith('#'):
            continue
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 9:
            continue
        tid = None
        for item in fields[8].split(';'):
            item = item.strip()
            if item.startswith('transcript_id'):
                tid = item.split('"')[1]
                break
        if tid is not None and tid in keep:
            fout.write(line)
with open(os.path.join(lnc, 'cpat_lncrna_ids.txt'), 'w') as fout:
    for tid in sorted(keep):
        fout.write(tid + '\n')
print('CPAT lncRNA GTF written:', out_gtf)
"""))

# -------------------------------------------------------- TE + counts ---
cells.append(code(r"""# TE overlap on BOTH lncRNA sets (bedtools intersect of lncRNA exons with the
# Phytozome repeat track). TE-lncRNA = exonic TE overlap over 50% (100% = fully
# TE-derived). The CPAT set uses the canonical file names (te_lncrna.gtf etc.)
# so the repo scripts work unchanged; the broader set gets a _cpc2feelnc suffix.
import os, re, subprocess
from collections import defaultdict
WORK = os.environ['WORK']
TE_BED = os.path.join(WORK, 'refs', 'te_phytozome.bed')

def get_tid(attrs):
    m = re.search(r'transcript_id "([^"]+)"', attrs)
    return m.group(1) if m else None

def te_overlap(lnc_gtf, suffix):
    te_dir = os.path.join(WORK, 'te')
    exon_bed = os.path.join(te_dir, 'lncrna_exons' + suffix + '.bed')
    overlap = os.path.join(te_dir, 'exon_te_overlap' + suffix + '.txt')
    te_list = os.path.join(te_dir, 'te_lncrna_list' + suffix + '.tsv')
    te_gtf = os.path.join(te_dir, 'te_lncrna' + suffix + '.gtf')
    summary = os.path.join(te_dir, 'te_overlap_summary' + suffix + '.tsv')
    with open(lnc_gtf) as fin, open(exon_bed, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) >= 9 and f[2] == 'exon':
                fout.write(f"{f[0]}\t{int(f[3]) - 1}\t{f[4]}\t{f[8]}\n")
    with open(overlap, 'w') as fout:
        subprocess.run(['bedtools', 'intersect', '-a', exon_bed, '-b', TE_BED, '-wo'],
                       stdout=fout, check=True)
    exon_len = defaultdict(int)
    with open(exon_bed) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            tid = get_tid(p[3])
            if tid is None:
                continue
            exon_len[tid] += int(p[2]) - int(p[1])
    te_cov = defaultdict(int)
    with open(overlap) as fh:
        for line in fh:
            p = line.rstrip('\n').split('\t')
            tid = get_tid(p[3])
            if tid is None:
                continue
            te_cov[tid] += int(p[-1])
    rows = []
    for tid, total in exon_len.items():
        frac = te_cov.get(tid, 0) / total if total > 0 else 0.0
        rows.append((tid, total, te_cov.get(tid, 0), round(frac, 4),
                     'TE-lncRNA' if frac > 0.50 else 'non-TE-lncRNA'))
    with open(te_list, 'w') as fout:
        fout.write('transcript_id\texon_length_bp\tte_overlap_bp\tte_fraction\tclass\n')
        for tid, total, cov, frac, cls in sorted(rows, key=lambda r: -r[3]):
            fout.write(f"{tid}\t{total}\t{cov}\t{frac}\t{cls}\n")
    te_ids = {r[0] for r in rows if r[4] == 'TE-lncRNA'}
    with open(lnc_gtf) as fin, open(te_gtf, 'w') as fout:
        for line in fin:
            if line.startswith('#'):
                continue
            tid = get_tid(line.split('\t')[8])
            if tid in te_ids:
                fout.write(line)
    n_total = len(rows)
    n_te = len(te_ids)
    n_full = sum(1 for r in rows if r[3] == 1.0)
    with open(summary, 'w') as fout:
        fout.write('metric\tvalue\n')
        fout.write(f"total_lncrna_transcripts\t{n_total}\n")
        fout.write(f"te_lncrna_gt50pct\t{n_te}\n")
        fout.write(f"fully_te_derived_100pct\t{n_full}\n")
        fout.write(f"non_te_lncrna\t{n_total - n_te}\n")
    print(f"[{suffix or 'CPAT'}] Total lncRNAs: {n_total}; TE-lncRNAs (>50%): {n_te}; fully TE-derived: {n_full}")
    return summary

# CPAT set first (canonical names), then the broader CPC2/FEELnc set.
te_overlap(os.path.join(WORK, 'lncrna', 'lncrna.gtf'), '')
te_overlap(os.path.join(WORK, 'lncrna', 'lncrna_cpc2_feelnc.gtf'), '_cpc2feelnc')
"""))

cells.append(code(r"""# featureCounts count matrix for the CPAT TE-lncRNAs across all 24 BAMs
# (repo script 07). STRANDED=0 — pilot evidence: unstranded. BAMs are in scratch;
# $WORK/bam holds symlinks to them (created in the batch check cell).
# If a BAM is missing, re-run the batch cell for that sample before this step.
!ls $WORK/bam/*.sorted.bam | wc -l
!STRANDED=$STRANDED FOXTAIL_ROOT=$WORK bash $REPO/scripts/07_counts.sh
!head -n 3 $WORK/counts/te_lncrna_count_matrix.tsv
"""))

cells.append(code(r"""# Same count matrix for the BROADER CPC2/FEELnc TE-lncRNA set (comparison set),
# with the same STRANDED=0. Reuses the BAM list the repo script wrote.
!featureCounts -T 4 -s $STRANDED -p --countReadPairs -a $WORK/te/te_lncrna_cpc2feelnc.gtf -o $WORK/counts/te_lncrna_cpc2feelnc_counts.txt $(cat $WORK/counts/bam_list.txt)
import os
counts_in = os.path.join(WORK, 'counts', 'te_lncrna_cpc2feelnc_counts.txt')
matrix_out = os.path.join(WORK, 'counts', 'te_lncrna_cpc2feelnc_count_matrix.tsv')
with open(counts_in) as fin, open(matrix_out, 'w') as fout:
    header = None
    for line in fin:
        if line.startswith('#'):
            continue
        parts = line.rstrip('\n').split('\t')
        if header is None:
            header = parts
            samples = [p.split('/')[-1].replace('.sorted.bam', '') for p in parts[6:]]
            fout.write('transcript_id\t' + '\t'.join(samples) + '\n')
            continue
        fout.write(parts[0] + '\t' + '\t'.join(parts[6:]) + '\n')
print('broader count matrix written:', matrix_out)
"""))

cells.append(md(r"""### Install the R environment (foxtail-rstats) — just before DESeq2

Moved here from Section 1 (v4 fix, 6 Dec 2026). The R env is only needed for DESeq2 and the figures, so it is installed now, after the batch loop, TE overlap and counting are already saved in `/kaggle/working`. The install is bounded by a 90-minute `timeout`: if it fails or times out, DESeq2 and the figures are skipped by the guard cells below and the notebook still finishes cleanly with the batch outputs saved. DESeq2 can then be run separately (fresh session or Colab) with `scripts/08_deseq2.R`.
"""))

cells.append(code(r"""# Install the R environment (foxtail-rstats) — MOVED HERE from Section 1 (v4 fix, 6 Dec 2026).
# In v3 this install ran in Section 1 and HUNG for 7+ h: the package list printed
# (293 packages, 323 MB) and a libmamba warning, then no "Transaction starting" and
# no output — the batch loop never started and 0 of 24 samples were done. The R env
# is only needed for DESeq2 and the figures, so it is installed HERE, after the batch
# loop, TE overlap and counting are already saved in /kaggle/working. The install is
# bounded by a 90-minute `timeout`: if it fails or times out, this cell writes
# RSTATS_FAILED.txt, DESeq2/figures are skipped by the guard cells below, and the
# notebook still finishes cleanly with the batch outputs saved. DESeq2 can then be
# run separately (fresh session or Colab) with scripts/08_deseq2.R.
import os, shutil, subprocess

MAMBA_BIN = '/kaggle/temp/mambaforge/bin/mamba'
R_ENV_DIR = '/kaggle/temp/mambaforge/envs/foxtail-rstats'
RSCRIPT = os.path.join(R_ENV_DIR, 'bin', 'Rscript')
R_YAML = os.path.join(REPO, 'envs', 'rstats.yaml')
MARKER = os.path.join(WORK, '.rstats_ok')
FAIL_NOTE = os.path.join(WORK, 'RSTATS_FAILED.txt')

def rstats_works():
    if not os.path.exists(RSCRIPT):
        return False
    try:
        r = subprocess.run([RSCRIPT, '-e', 'library(DESeq2); packageVersion("DESeq2")'],
                           capture_output=True, text=True, timeout=300)
        return r.returncode == 0
    except Exception as e:
        print('DESeq2 check error:', e)
        return False

if rstats_works():
    print('foxtail-rstats already installed and DESeq2 loads — skipping install.')
else:
    if os.path.exists(R_ENV_DIR):
        print('Removing broken/partial foxtail-rstats env and reinstalling fresh...')
        shutil.rmtree(R_ENV_DIR, ignore_errors=True)
    print('Installing foxtail-rstats from', R_YAML, '(timeout 90 min)...')
    cmd = ['timeout', '5400', MAMBA_BIN, 'env', 'create', '-f', R_YAML]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, bufsize=1)
    for line in proc.stdout:
        print(line, end='', flush=True)
    rc = proc.wait()
    print('mamba env create exit code:', rc, '(124 = timed out at 90 min)')
    if rc == 0 and rstats_works():
        print('foxtail-rstats installed and DESeq2 loads.')
    else:
        print('WARNING: foxtail-rstats install did NOT complete (exit code %s).' % rc)
        print('DESeq2 and figures will be SKIPPED. Batch outputs are already saved.')

if rstats_works():
    os.environ['PATH'] = os.path.join(R_ENV_DIR, 'bin') + ':' + os.environ['PATH']
    with open(MARKER, 'w') as fh:
        fh.write('foxtail-rstats OK, DESeq2 loads\n')
    print('R env ready. Marker written:', MARKER)
else:
    if os.path.exists(MARKER):
        os.remove(MARKER)
    with open(FAIL_NOTE, 'w') as fh:
        fh.write('foxtail-rstats (R 4.3 + DESeq2) could not be installed in this session.\n')
        fh.write('The install is bounded by a 90-minute timeout; it failed or timed out.\n')
        fh.write('Batch outputs (counts, GTFs) in /kaggle/working are unaffected.\n')
        fh.write('Run DESeq2 separately, e.g. in a fresh session or on Colab:\n')
        fh.write('  Rscript scripts/08_deseq2.R   (with FOXTAIL_ROOT=/kaggle/working)\n')
    print('Wrote', FAIL_NOTE, '- DESeq2/figures will be skipped by the guard cells.')
"""))

cells.append(code(r"""# DESeq2 on the CPAT TE-lncRNA count matrix (primary analysis): full model
# ~ genotype * treatment * timepoint, interaction by LRT, per-timepoint contrasts
# (repo script 08). Needs the R packages in foxtail-rstats.
# The broader-set matrix (counts/te_lncrna_cpc2feelnc_count_matrix.tsv) can be
# analysed the same way by pointing the script at it.
# GUARD (v4): run only if the foxtail-rstats install cell wrote the .rstats_ok
# marker. If the R env install failed or timed out, skip cleanly — the batch
# outputs (counts, GTFs) are already saved and DESeq2 can be run separately.
import os, subprocess, glob
RSCRIPT = '/kaggle/temp/mambaforge/envs/foxtail-rstats/bin/Rscript'
MARKER = os.path.join(WORK, '.rstats_ok')
if os.path.exists(MARKER) and os.path.exists(RSCRIPT):
    print('Running DESeq2 (script 08)...')
    env = dict(os.environ)
    env['FOXTAIL_ROOT'] = WORK
    env['FOXTAIL_REPO'] = REPO
    r = subprocess.run([RSCRIPT, os.path.join(REPO, 'scripts', '08_deseq2.R')], env=env)
    print('DESeq2 exit code:', r.returncode)
    if r.returncode != 0:
        print('WARNING: DESeq2 exited non-zero. Count matrices are saved; rerun script 08 separately.')
else:
    print('SKIPPING DESeq2: foxtail-rstats is not available (install failed or timed out).')
    print('Batch outputs (counts, GTFs) are saved in /kaggle/working. Run DESeq2 separately,')
    print('e.g. in a fresh session or on Colab, with: Rscript scripts/08_deseq2.R')
for f in sorted(glob.glob(os.path.join(WORK, 'results', 'deseq2', '*'))):
    print(' ', os.path.basename(f))
"""))

cells.append(code(r"""# Figures 1-5 (repo script 09): 300 DPI TIFF, 85/170 mm, BMC format.
# Figures needing inputs not yet produced carry TODO markers in the script;
# the figures that can be built now are written to $WORK/figures.
# GUARD (v4): figures need R too; skip if foxtail-rstats is not available.
import os, subprocess, glob
RSCRIPT = '/kaggle/temp/mambaforge/envs/foxtail-rstats/bin/Rscript'
MARKER = os.path.join(WORK, '.rstats_ok')
if os.path.exists(MARKER) and os.path.exists(RSCRIPT):
    print('Running figure script 09...')
    env = dict(os.environ)
    env['FOXTAIL_ROOT'] = WORK
    env['FOXTAIL_REPO'] = REPO
    r = subprocess.run([RSCRIPT, os.path.join(REPO, 'scripts', '09_figures.R')], env=env)
    print('Figures exit code:', r.returncode)
else:
    print('SKIPPING figures: foxtail-rstats is not available (install failed or timed out).')
for f in sorted(glob.glob(os.path.join(WORK, 'figures', '*'))):
    print(' ', os.path.basename(f))
"""))

# ------------------------------------------------------------- summary ---
cells.append(md(r"""## 5. Summary — and download the outputs before the session ends

Read the summary below, then **download the outputs**. Everything under
`/kaggle/working` is saved as the notebook output (commit with "Save & Run All" so
it persists), but download the key files to your own computer as well: the count
matrices, the DESeq2 results, the figures, and the `lncrna/` and `te/` GTFs.
**BAMs are NOT saved** — they live in scratch and are lost when the session ends.
That is by design: 24 BAMs do not fit in the 20 GB `/kaggle/working`, and the count
matrix (not the BAMs) is what the paper needs. If you need BAMs later, re-run the
batch cell in a new session; `progress.csv` means only the missing BAMs are rebuilt.

**Two VERIFY items before writing up:**
1. Annotation IDs: results here use NCBI gene IDs, not the paper's Seita IDs.
   Swap in the Phytozome v2.2 GTF (Section 2) for the final paper.
2. featureCounts strandedness: STRANDED=0 was used (pilot evidence: unstranded).
   State it in the Methods.
"""))

cells.append(code(r"""# Summary table: samples done, alignment rates, counts, and output files.
import os, glob
print('=== Samples finished (progress.csv) ===')
prog = os.path.join(WORK, 'progress.csv')
done = [l.split(',')[0] for l in open(prog) if l.strip().endswith(',done')] if os.path.exists(prog) else []
print(f'{len(done)} of 24 done:', ', '.join(done) if done else 'none yet')
print()
print('=== Alignment rates (flagstat, overall) ===')
for f in sorted(glob.glob(os.path.join(WORK, 'bam', '*.flagstat.txt'))):
    first = open(f).readline().strip()
    print(os.path.basename(f).replace('.flagstat.txt', ''), '-', first)
print()
print('=== Counts ===')
for p in [os.path.join(WORK, 'assembly', 'merged.gtf'),
          os.path.join(WORK, 'lncrna', 'lncrna_cpc2_feelnc.gtf'),
          os.path.join(WORK, 'lncrna', 'lncrna.gtf'),
          os.path.join(WORK, 'te', 'te_lncrna.gtf'),
          os.path.join(WORK, 'te', 'te_lncrna_cpc2feelnc.gtf'),
          os.path.join(WORK, 'counts', 'te_lncrna_count_matrix.tsv'),
          os.path.join(WORK, 'counts', 'te_lncrna_cpc2feelnc_count_matrix.tsv')]:
    if os.path.exists(p):
        n = sum(1 for _ in open(p))
        print(os.path.basename(p), '-', n, 'lines')
    else:
        print(os.path.basename(p), '- MISSING')
print()
print('=== DESeq2 outputs ===')
for f in sorted(glob.glob(os.path.join(WORK, 'results', 'deseq2', '*'))):
    print(' ', os.path.basename(f))
print()
print('=== Figures ===')
for f in sorted(glob.glob(os.path.join(WORK, 'figures', '*'))):
    print(' ', os.path.basename(f))
print()
print('=== /kaggle/working size (must stay under 20 GB) ===')

print()
print('=== R environment (foxtail-rstats) ===')
if os.path.exists(os.path.join(WORK, '.rstats_ok')):
    print('OK — DESeq2 was available.')
elif os.path.exists(os.path.join(WORK, 'RSTATS_FAILED.txt')):
    print('FAILED — see RSTATS_FAILED.txt; DESeq2/figures were skipped. Batch outputs are saved.')
else:
    print('Not attempted yet (install cell runs just before DESeq2).')
"""))

cells.append(code(r"""!du -sh $WORK
!du -sh $WORK/* | sort -h
!echo "files in /kaggle/working: $(find $WORK -type f | wc -l) (rough cap ~500)"
!df -h /kaggle/working | tail -n 1
"""))

nb = {
    "nbformat": 4,
    "nbformat_minor": 5,
    "metadata": {
        "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
        "language_info": {"name": "python", "version": "3.10.0"},
    },
    "cells": cells,
}

with open(OUT, "w") as fh:
    json.dump(nb, fh, indent=1)
print("wrote", OUT, "cells:", len(cells))
