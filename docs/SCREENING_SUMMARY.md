# Foxtail Pfam + Rfam + CPAT screening (broader 2,090 / TE 334 / candidates 27 / shared5)

Date run: 19-20 Dec 2026 UTC. Kernels: arafatvai/foxtail-pfam-rfam-cpat v2 (Rfam+CPAT COMPLETE stages, Pfam download failed, kernel ERROR by design), arafatvai/foxtail-pfam-only v5 COMPLETE.
Previous foxtail-cpat-fix ERROR cause: notebook assumed /kaggle/temp/mambaforge existed on fresh session; fixed by Miniforge bootstrap + libgfortran.so.3->so.5 symlink (Rscript 4.3.3 smoke test passed).
Inputs: datasets foxtail-final-gtfs + foxtail-cpat-model (READY), genome NCBI GCF_000263155.2, gffread 0.12.9, broader.fa 2,090 seqs.

## Pfam
TransDecoder 5.7.1 LongOrfs -m 30 (min ORF 30 aa); 18,311 ORFs, longest ORF per transcript for 2,080/2,090 transcripts.
HMMER 3.4 hmmscan --cut_ga vs Pfam-A release 39.0.
382 domain hit rows; 253/2,090 broader transcripts with >=1 hit (12.1%); 40/334 TE (12.0%);
candidates27 with hit: MSTRG.17215.1, MSTRG.18297.1, MSTRG.22376.4 (3/27);
shared5 with hit: MSTRG.17215.1 (Plant_tran PF04827.22 E=1.4e-28; DDE_Tnp_4 PF13359.14 E=7.9e-07),
MSTRG.22376.4 (Retrotran_gag_2 PF14223.15 E=1.4e-12). MSTRG.18297.1: Dimer_Tnp_hAT PF05699.21 E=1.4e-22.
Top families: LRR_1 73, LRR_8 18, RRT15 11, Antimicrobial21 10, LRR_6 9, Exo70_C 9, LRR_14 8, NB-ARC 8.
Files: pfam_hits.tsv, pfam_domtbl.tsv, pfam_tbl.tsv, pfam_summary.json, orf_summary.tsv, pfam_relnotes.txt.

## Rfam
Infernal 1.1.5 cmscan --cut_ga --rfam --clanin Rfam.clanin --fmt 2 vs Rfam 15.1 (4,227 families).
Note: --nohmmonly was rejected by Infernal 1.1.5 (flag removed; default is full CM search), ran without it.
171 hit rows; 58/2,090 broader transcripts (2.8%); 28/334 TE (8.4%); candidates27: 0; shared5: 0.
By family (rows): LSU_rRNA_archaea 20, LSU_rRNA_eukarya 19, LSU_rRNA_bacteria 19, snoZ103 18,
SSU_rRNA_eukarya/microsporidia/archaea/bacteria 11 each, snoR77 8, MIR166 6, snoR1 4, SNORD14 3,
MIR2118 3, snoZ112/snoR2/snoU49/snoZ199/snoR64/MIR396/snoZ157/5_8S_rRNA/MIR171_1 2 each, rest 1.
Best-in-clan (olp ^) rows 34 on 30 transcripts. Files: rfam_hits.tsv (reparsed fmt2 with idx column), rfam_tbl.tsv, rfam_README.txt.

## CPAT (sensitivity only)
CPAT 3.0.5, pilot Setaria model, cutoff coding_prob < 0.364.
Scored 1,921/2,090; 169 no-ORF (unscored). Conservative subset 101 transcripts (5.3% of scored);
TE in subset 21/334; candidates27 in subset: MSTRG.11821.2 only (prob 0.111);
shared5 in subset: none (probs 0.408-0.630). 5 candidates were no-ORF/unscored:
MSTRG.15364.1, MSTRG.18622.1, MSTRG.21378.1, MSTRG.22091.1, MSTRG.2793.1.
Files in ../cpat_output/: cpat_best.tsv, cpat_lncrna_ids.txt (101), cpat_candidates.no_ORF.txt (169),
cpat_candidates.ORF_prob.tsv, CPAT_run_info.log.
Caveat: pilot CPAT model is weak; 101/1,921 passing is a sensitivity flag, not a redefinition of the CPC2/FEELnc set.
