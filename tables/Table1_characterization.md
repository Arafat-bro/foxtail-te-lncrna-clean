# Table 1. Characteristics of broader, TE-derived and non-TE lncRNA transcripts

| Metric | Broader lncRNA | TE-lncRNA | Non-TE lncRNA |
|---|---|---|---|
| Transcripts (n) | 2,090 | 334 | 1,756 |
| Genes (n) | 1,486 | 247 | 1,255 |
| Share of broader transcripts (%) | 100.0 | 16.0 | 84.0 |
| Spliced transcript length, median [IQR] (bp) | 739.5 [447-1,284.5] | 586.5 [369.2-1,313.8] | 764 [471-1,281.2] |
| Spliced transcript length, mean (bp) | 1,048.1 | 1,058.8 | 1,046.1 |
| Spliced transcript length, range (bp) | 200-6,439 | 203-5,853 | 200-6,439 |
| Exons per transcript, median [IQR] | 2 [2-3] | 2 [2-3] | 2 [2-3] |
| Exons per transcript, mean | 2.61 | 2.53 | 2.62 |
| Two-exon transcripts, n (%) | 1,381 (66.1%) | 220 (65.9%) | 1,161 (66.1%) |
| Monoexonic transcripts (n) | 0 | 0 | 0 |
| Genomic span, median [IQR] (bp) | 1,910.5 [891-4,232.5] | 2,881.5 [920.2-7,120] | 1,735.5 [888.5-3,775] |
| TE fraction of spliced length, median [IQR] | 0.017 [0.000-0.259] | 0.981 [0.698-1.000] | 0.000 [0.000-0.102] |
| Fully TE-derived transcripts, TE fraction = 1, n (%) | 152 (7.3%) | 152 (45.5%) | 0 (0.0%) |
| No TE overlap, TE fraction = 0, n (%) | 990 (47.4%) | 0 (0.0%) | 990 (56.4%) |
| Pfam-A hit, retained and flagged, n (%) | 253 (12.1%) | 40 (12.0%) | 213 (12.1%) |
| Rfam hit, retained and flagged, n (%) | 58 (2.8%) | 28 (8.4%) | 30 (1.7%) |
| CPAT conservative subset, coding prob. < 0.364, n / scored (unscored no-ORF) | 101 / 1,921 scored (169 unscored) | 21 / 291 scored (43 unscored) | 80 / 1,630 scored (126 unscored) |

TE-lncRNA: TE fraction > 0.50 of spliced transcript length (n = 334); non-TE lncRNA: TE fraction <= 0.50 (n = 1,756), including one transcript at exactly 0.50. Gene counts do not add across TE/non-TE sets: 16 genes have transcripts in both sets (247 + 1,255 - 16 = 1,486 broader genes). No monoexonic transcript is present in the retained set (minimum 2 exons). Source: prep/lncrna_characterization.tsv, cross-checked against prep/lncrna_summary.tsv.

Pfam/Rfam hits are flags on retained transcripts, not exclusions: the catalogue, Figs 1-3 and Table 2 all retain them. Of the 3 Pfam-positive candidates all domains are transposon-derived; non-TE Pfam hits in the broader set (213) are likewise retained and flagged, so Table 1, Table 2 and Figs 1-3 use the same 2,090/334/1,756 denominators. CPAT denominators are scored transcripts only in all three columns; unscored transcripts had no ORF found by CPAT (169 broader = 43 TE + 126 non-TE).
