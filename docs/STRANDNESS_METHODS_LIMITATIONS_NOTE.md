# Strandness, counting flags, and screening-retention note (Methods/Limitations source)

Date: 20 Dec 2026. For document Methods + Limitations. No recount performed; pilot evidence does not contradict -s 0.

## Why featureCounts -s 0 on VAHTS Universal V6 libraries

Han et al. (2026) report strand-specific poly(A) libraries (VAHTS Universal V6, Illumina NovaSeq 6000 PE150). Empirical strandedness test on the pilot library (Colab, 6 Dec 2026, recorded in `scripts/kaggle/build_kaggle.py` lines 425-428) nevertheless behaved as unstranded. Strandness was not separately re-tested across all four execution chunks; the pilot-library result was applied to all samples:

- featureCounts `-s 0` (unstranded): **12,783 assigned reads**
- `-s 1` (stranded): **6,457 assigned**
- `-s 2` (reverse-stranded): **6,328 assigned**
- `-s 1 + -s 2 = 12,785`, i.e. essentially the same reads split almost equally between the two strand orientations (difference of 2 reads from the -s 0 total, attributable to ambiguous-overlap handling).

If the libraries were effectively stranded in either orientation, one of -s 1 / -s 2 would have retained nearly all 12,783 assigned reads and the other almost none. The near-equal split is the signature of unstranded behaviour in the delivered data, whatever the kit specification. Counting with -s 1 or -s 2 would therefore discard about half the assignable reads arbitrarily by orientation. All counts (lncRNA-only and full-transcriptome recount) used `-s 0` for this reason. This evidence must be stated in Methods; do not describe the libraries simply as "stranded" without the empirical caveat.

## Consequence: antisense-overlapping candidates need explicit caution

Under -s 0, reads overlapping a protein-coding gene on the opposite strand cannot be separated by strand from the overlapping lncRNA. In Table 2, **8 of 27 candidates overlap a protein-coding gene (distance_bp = 0), and 7 of those 8 are antisense (same_strand = False)**:

MSTRG.25346.1 (shared 12 h headline; antisense to LOC101780801, flavanone 3-dioxygenase 2), MSTRG.22411.1 (antisense to defense RLK LOC101771984), MSTRG.11056.1, MSTRG.21650.1, MSTRG.15364.1, MSTRG.19707.1, MSTRG.21417.1. The eighth overlapping candidate, MSTRG.2793.1, is same-strand.

Transcript-level unique counting still excludes reads ambiguous between overlapping features (Unassigned_Ambiguity 12.92-18.12% in Supp_assignment_QC_24.tsv), so retained counts come from non-overlapping exonic regions; but for these 7 antisense candidates, signal bleed from the overlapping mRNA cannot be excluded by strand, and they must be flagged as lower-confidence / validation-priority in the text. MSTRG.25346.1 in particular must not be headlined without this caveat. A stranded recount is NOT advisable on current evidence: it would halve assignable reads without separating strands that the pilot shows are not separated in the data.

## Exact counting flags: combined_tx vs combined_tx_frac

Source: `prep/build_combined_counts.py` (same in both full-counts notebooks). Base for all three counts per sample:

`featureCounts -T 4 -s 0 -p --countReadPairs -t exon`

- `combined_tx` (primary DE matrix): base + `-g transcript_id -a combined_transcriptome.gtf`. Unique, unambiguous read pairs only; multi-mapping and multi-feature-overlapping pairs are unassigned.
- `combined_gene`: base + `-g gene_id -a combined_transcriptome.gtf`.
- `combined_tx_frac` (sensitivity only): base + `-M --fraction -O -g transcript_id -a combined_transcriptome.gtf`. `-M` counts multi-mapping pairs, `--fraction` splits each pair fractionally across its alignments/features, `-O` allows assignment to all overlapping features.

Fractional total can be slightly **below** unique total for a transcript (e.g. MSTRG.11056.1: fractional 106.5 vs unique 107 over 24 samples, ratio 0.9953, a difference of 0.5). In default featureCounts without `-O`, a pair overlapping two features is discarded as Unassigned_Ambiguity (count 0), never assigned wholly (count 1), so `-O --fraction` adds fractional shares (e.g. +0.5) rather than lowering a whole count to a fraction. The 0.5 difference for MSTRG.11056.1 is consistent with paired-end fractional weighting/rounding edge cases under `-M --fraction -O` (for example, pairs where the mates carry differing alignment/overlap multiplicity), not with default mode assigning multi-feature pairs wholly. Ratio marginally below 1 is therefore not an error. Multimap ratio in Table 2 = fractional total / unique total over 24 samples.

## Pfam/Rfam retention limitation (broader catalogue)

The broader 2,090 catalogue retains flagged transcripts; Pfam/Rfam hits are flags, not exclusions (Table 1, Figs 1-3, Table 2 use identical denominators). Limitations must state: the broader catalogue retains potential coding/NLR fragments (**Pfam-A hit 253/2,090, 12.1%**; top domains are classic plant protein-coding defense domains, e.g. LRR and NB-ARC families) and structural RNAs (**Rfam hit 58/2,090, 2.8%**, including rRNA, snoRNA and miRNA families; TE subset 28/334, 8.4%). None of the 27 DE TE-lncRNA candidates has a non-TE Pfam domain or any Rfam hit: the 3 Pfam-positive candidates (MSTRG.17215.1, MSTRG.18297.1, MSTRG.22376.4) carry only transposon domains (Plant_tran/DDE_Tnp, Dimer_Tnp_hAT, Retrotran_gag), consistent with TE origin, and Rfam is 0/27 candidates and 0/5 shared.

## CPAT denominator note

CPAT conservative subset (coding probability < 0.364), scored denominators consistent across Table 1 columns: broader **101 / 1,921 scored (169 unscored, no ORF)**, TE **21 / 291 scored (43 unscored)**, non-TE **80 / 1,630 scored (126 unscored)**. CPAT is a weak pilot model (Youden 0.34) used as sensitivity flag only, never as a filter; see CPAT_CANDIDATE_METRICS.tsv.
