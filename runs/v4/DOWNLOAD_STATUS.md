# Foxtail v4 output — RECOVERED 7 Dec 2026 ~11:25 Dhaka

All 42 files downloaded from Kaggle signed GCS URLs (script version 379010972) before expiry.
Every file HTTP 200; all 42 present, non-empty. Verified:
- 9 StringTie GTFs (~53-57 MB each, 36,708-40,779 transcripts each) — JG21_CK_12h x3, JG21_CK_24h x3, rdm12_CK_12h x3
- 10 flagstat files (JG21_CK_12h/24h + rdm12_CK_12h + rdm12_CK_24h_rep1) — e.g. JG21_CK_12h_rep1: 96.72% mapped, 96.27% primary mapped (matches pilot 96.27%)
- 20 fastp reports (10 html + 10 json) — e.g. rdm12_CK_24h_rep1: 42,168,042 -> 41,767,762 reads (matches browser spot-check)
- progress.csv (9 samples "done"), config/run_table.tsv (SRR accessions + ENA links), cpat/setaria_hexamer.tsv
- Total: 482 MB

NOT recovered (never saved by v4): no BAMs, no count matrix, no merged GTF, no lncRNA/TE classification, no DESeq2.
The 9 GTFs can be uploaded as a Kaggle dataset for the final merge session.
Remaining to run: 15 samples (rdm12_CK_24h_rep2/3 + all 12 INOC; rdm12_CK_24h_rep1 needs re-assembly).
Chunk plan: 6 samples per session, 4 chunks — see ../CHUNK_PLAN_2026-12-07.md.

Signed URLs expired 1h after generation (last ~12:19 Dhaka 7 Dec) — the .tsv files here are the audit record only.
