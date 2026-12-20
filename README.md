# Transposable element-derived long non-coding RNAs in foxtail millet panicles challenged with *Sclerospora graminicola*

Reanalysis of JG21 and its resistant mutant rdm12. Single author: **Muhammad Sirajuddaula**, Department of Genetics and Plant Breeding, Sher-e-Bangla Agricultural University, Dhaka, Bangladesh. Target journal: *New Plant Protection*. No funding was received for this study.

## Overview

This repository contains tables, supplementary tables, screening notes and analysis scripts for a reanalysis of 24 foxtail millet (*Setaria italica*) panicle RNA-seq libraries (NCBI BioProject **PRJNA1299158**, Han et al. 2026, *BMC Plant Biology*, DOI 10.1186/s12870-026-08520-y). Genotypes are JG21 (susceptible) and rdm12 (resistant EMS mutant), sampled 12 h and 24 h after inoculation with *Sclerospora graminicola* or mock treatment, three replicates per group. Tissue is panicle at booting stage, not leaf. Libraries are poly(A)-enriched, so only polyadenylated lncRNAs are captured.

## Reference genome and annotation

- Genome and annotation: **NCBI assembly GCF_000263155.2** (*Setaria_italica*_v2.0), Annotation Release 103. All gene identifiers are NCBI LOC identifiers.
- Transposable element intervals: Phytozome Sitalica_312_v2.2 RepeatMasker annotation, mapped to NCBI GCF_000263155.2 accessions (no unmapped intervals), merged before overlap calculation. No TE family/class breakdown is reported.
- Earlier drafts of this repository referred to a Phytozome/Ensembl v2.2 reference; that wording is superseded by the NCBI assembly above.

## Main results

- 2,090 candidate lncRNA transcripts from 1,486 genes (CPC2 + FEELnc, all multi-exonic).
- 334 TE-lncRNAs (247 genes, 16.0%; >50% exonic TE overlap), 152 fully TE-derived; 1,756 non-TE lncRNAs.
- TE-lncRNAs are shorter than non-TE lncRNAs (median 586.5 vs 764.0 bp); 240 of 334 (71.9%) lie within 10 kb of a protein-coding gene.
- Full-transcriptome counting (37,851 transcripts: 35,761 protein-coding + 2,090 lncRNA) and DESeq2: 11 TE-lncRNAs differentially expressed in JG21 at 12 h, 18 in rdm12 at 12 h, 3 in JG21 at 24 h and 1 in rdm12 at 24 h (adjusted p < 0.05).
- Five TE-lncRNAs responded in both genotypes at 12 h (MSTRG.25346.1, MSTRG.23473.1, MSTRG.14814.7, MSTRG.17215.1, MSTRG.22376.4); MSTRG.23473.1 also responded in rdm12 at 24 h (adjusted p = 6.4 x 10^-6).
- 27 unique candidate TE-lncRNAs across four inoculation contrasts and two interaction tests (41 hits).
- Of 18 candidates within 10 kb of a protein-coding gene, three have defense-related neighbours by product name; Gene Ontology enrichment was null (smallest q = 0.28). Cis-proximity is an association, not evidence of regulation.
- Screening: Pfam transposon-domain hits in 3 of 27 candidates, no non-transposon Pfam domain, Rfam hits in none. CPAT was a sensitivity screen only (weak pilot model), not a filter.

## Methods summary and caveats

Reads were trimmed with fastp, aligned with HISAT2, assembled per sample with StringTie and merged against the NCBI reference. Counting used featureCounts at transcript level on a combined protein-coding plus lncRNA annotation, so DESeq2 size factors and dispersions come from the full transcriptome. Log2 fold changes are ashr-shrunk for reporting.

Two limitations are stated plainly:

1. **Batch-treatment confounding.** Sequencing/assembly batch is confounded with treatment in the source data, so inoculated-versus-control differences cannot be separated from batch effects. All expression differences are associations.
2. **Unstranded counting.** Although the VAHTS Universal V6 kit is described as strand-specific, a pilot-library test assigned reads almost equally under the two stranded settings (6,457 vs 6,328), the behaviour of unstranded data, so counting used featureCounts `-s 0`. Seven antisense-overlapping candidates, including MSTRG.25346.1, are lower-confidence and need validation.

No candidate has been functionally validated; qRT-PCR and perturbation are still needed.

## Repository contents

- `tables/` — Table 1 (characterisation), Table 2 (27 candidates), Table 3 (cis-proximity summary)
- `supplementary/` — assignment QC for 24 samples, chromosome distribution, broader-lncRNA differential expression
- `scripts/` — characterisation, combined-annotation, DESeq2, shrinkage, table and figure scripts
- `docs/` — strandness/limitations note, Gene Ontology notes, Pfam/Rfam/CPAT screening summary

Figure image files (TIFF/PNG) and the Additional file 1 workbook are supplied with the journal submission; their underlying data are in `tables/` and `supplementary/` here.

## Data availability

Raw reads: NCBI BioProject PRJNA1299158. Reference genome and annotation: NCBI GCF_000263155.2, Annotation Release 103.
