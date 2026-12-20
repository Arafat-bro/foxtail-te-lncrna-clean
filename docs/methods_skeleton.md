# Methods (skeleton, target 1000 words)

## Plant material and inoculation

Foxtail millet (*Setaria italica*) genotypes JG21 (susceptible) and rdm12 (a
resistant ethyl methanesulfonate mutant of JG21) were grown in experimental
fields in Taigu District, Shanxi Province, China. The resistant cultivar is
called rdm12 in Han et al. 2026; the BioSample records list it as M12. Both
names refer to the same genotype.

*Sclerospora graminicola* sporangia were collected from field-infected panicles
showing early "gray-back" symptoms, suspended in sterile water, and adjusted
to 3 x 10^5 sporangia per mL. Inoculation was performed at the booting stage by
injecting 1 mL of suspension into the middle of each panicle. Control plants
were inoculated with sterile water. Panicles (spikes) were collected at 12 h
and 24 h after inoculation, with three biological replicates per genotype,
treatment, and timepoint, giving 24 samples in total.

## RNA sequencing

Total RNA was extracted from panicle tissue. Poly(A) enrichment was performed
to enrich mRNA. Strand-specific libraries were constructed with the VAHTS
Universal V6 RNA-seq Library Prep Kit and sequenced on an Illumina NovaSeq
6000 platform in paired-end 150 bp mode. Raw reads are available under
BioProject PRJNA1299158 (24 SRA accessions; see config/samples.csv).

## Read processing and alignment

Raw reads were quality controlled and adapter trimmed with fastp v0.23.2,
discarding reads shorter than 50 bp. Clean reads were aligned to the *Setaria
italica* reference genome v2.2 (Phytozome / Ensembl Plants) with HISAT2
v2.2.1 using --mm --no-softclip. Alignments were sorted and indexed with
samtools (sort -m 500M -@ 4). Alignment quality was summarised with MultiQC.

## Transcript assembly and lncRNA identification

Transcripts were assembled per sample with StringTie2, guided by the reference
annotation, and merged with StringTie2 --merge. The merged assembly was
compared with the reference annotation using gffcompare. Transcript sequences
were extracted with gffread. Coding potential was assessed with CPC2, and
lncRNA classification was performed with FEELnc (filter and codpot, shuffle
mode). Transcripts called noncoding by CPC2 and classified as lncRNA by
FEELnc were retained as lncRNAs. If fewer than 500 lncRNAs pass these
filters, the CPC2 cutoff is relaxed and PLEK is added as a second classifier.

## TE annotation and TE-lncRNA classification

The primary TE annotation was derived from the Ensembl Plants soft-masked
genome FASTA: lowercase (masked) intervals were extracted as TE candidate
loci, and repeat family and class were taken from BioMart repeat features.
Two backups are documented in scripts/00_setup_refs.sh: RepeatMasker with
the Viridiplantae library, and the 30,706 TE loci in the supplementary
material of Zhang et al. 2015 (DNA Research). LncRNA exon intervals were
intersected with the TE annotation using bedtools intersect. A lncRNA was
classified as a TE-lncRNA when more than 50% of its exonic length overlapped
TE sequence, or when it was fully TE-derived (100% overlap).

## Quantification and differential expression

Read counts for TE-lncRNAs were generated with featureCounts v2.0.3
(subread) in paired-end mode with --countReadPairs. Differential expression
was tested with DESeq2. The full model was ~ genotype * treatment *
timepoint. The genotype by treatment interaction was tested by likelihood
ratio test against a reduced model without the genotype:treatment term.
Per-timepoint contrasts (inoculated versus control within each genotype, and
rdm12 versus JG21 under inoculation) were tested on the 12 h and 24 h
subsets using a combined genotype-by-treatment group factor. P values were
adjusted by the Benjamini-Hochberg method; a transcript was called
differentially expressed at adjusted p < 0.05.

## Cis-proximity and functional enrichment

TE-lncRNA loci were mapped against annotated defense-related genes using
bedtools closest. A TE-lncRNA was called cis-proximal when it lay within
10 kb of a defense-related gene. Gene Ontology enrichment of the nearby
defense genes was tested with clusterProfiler.

## Scope caveats

This analysis captures polyadenylated TE-lncRNAs only. Non-polyadenylated
TE transcripts are outside scope because the libraries are poly(A)-enriched.
Expression is measured at transcript level, not insertion dynamics, so no
claim of transposition is made. Cis-proximity is an association, not proof
of regulation.

## Data availability

Raw reads: PRJNA1299158. Reference genome and annotation: *Setaria italica*
v2.2, Ensembl Plants. Analysis code: this repository.
