#!/usr/bin/env Rscript
# Foxtail TE-lncRNA: lfcShrink (ashr) on saved full-transcriptome DDS objects.
# 19 Dec 2026. ashr installed locally as Posit binary (noble) into
# ~/.cache/foxtail-Rlib; run with R_LIBS_USER=~/.cache/foxtail-Rlib.
# Original deseq2_results_full/*.csv files are NOT overwritten: shrunk
# results go to deseq2_results_full/lfcshrink_ashr/{full,te_broader,
# lnc_broader,protein_coding}/ with the original schema
# (log2FoldChange = unshrunk, log2FoldChange_shrunk = ashr) + svalue.
# Per-timepoint contrasts only (same 6 as prep/deseq2_full.R);
# interaction LRTs have no single contrast coefficient to shrink.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(requireNamespace("ashr", quietly = TRUE))
cat("DESeq2", as.character(packageVersion("DESeq2")),
    "ashr", as.character(packageVersion("ashr")), "\n")

base <- path.expand(".")
res_root <- file.path(base, "deseq2_results_full")
out_root <- file.path(res_root, "lfcshrink_ashr")
te_ids <- readLines(file.path(base, "prep", "te_ids.txt"))
lnc_ids <- readLines(file.path(base, "prep", "lnc_ids.txt"))
stopifnot(length(te_ids) == 334, length(lnc_ids) == 2090)

for (tp in c("12", "24")) {
  d <- readRDS(file.path(res_root, paste0("dds_full_", tp, "h.rds")))
  cat("tp", tp, "dim", dim(d), "\n")
  biotype <- ifelse(rownames(d) %in% te_ids, "TE_lncRNA",
             ifelse(rownames(d) %in% lnc_ids, "lncRNA_nonTE", "protein_coding"))
  contrasts <- list(
    JG21_inoc_vs_ctrl  = c("group", "JG21_inoculated", "JG21_control"),
    rdm12_inoc_vs_ctrl = c("group", "rdm12_inoculated", "rdm12_control"),
    rdm12_vs_JG21_inoc = c("group", "rdm12_inoculated", "JG21_inoculated"))
  for (nm in names(contrasts)) {
    r <- results(d, contrast = contrasts[[nm]])
    s <- lfcShrink(d, contrast = contrasts[[nm]], type = "ashr", res = r)
    stopifnot(identical(rownames(r), rownames(s)))
    label <- paste0("de_", nm, "_", tp, "h")
    for (setname in c("full", "te_broader", "lnc_broader", "protein_coding")) {
      idx <- switch(setname, full = rep(TRUE, nrow(r)),
                    te_broader = rownames(r) %in% te_ids,
                    lnc_broader = rownames(r) %in% lnc_ids,
                    protein_coding = !(rownames(r) %in% lnc_ids))
      df <- data.frame(transcript_id = rownames(r)[idx],
                       biotype = biotype[idx],
                       as.data.frame(r)[idx, ], check.names = FALSE)
      df$log2FoldChange_shrunk <- s$log2FoldChange[idx]
      df$svalue <- if ("svalue" %in% colnames(s)) s$svalue[idx] else NA_real_
      df$shrink_method <- "ashr"
      df <- df[order(df$padj, na.last = TRUE), ]
      dir.create(file.path(out_root, setname), recursive = TRUE,
                 showWarnings = FALSE)
      write.csv(df, file.path(out_root, setname, paste0(label, ".csv")),
                row.names = FALSE)
    }
    te_idx <- rownames(r) %in% te_ids
    cat(label, "TE padj<0.05:", sum(r$padj[te_idx] < 0.05, na.rm = TRUE),
        "of", sum(!is.na(r$padj[te_idx])), "tested;",
        "TE max |unshrunk LFC|", round(max(abs(r$log2FoldChange[te_idx]), na.rm = TRUE), 2),
        "-> max |shrunk|", round(max(abs(s$log2FoldChange[te_idx]), na.rm = TRUE), 2), "\n")
    rm(r, s); gc(verbose = FALSE)
  }
  rm(d); gc(verbose = FALSE)
}

# PCA percent variance (lost in pca_data_full.csv): recompute exactly as
# prep/deseq2_full.R did (vst blind=FALSE, plotPCA default ntop=500)
# and verify coordinates reproduce the saved CSV.
dds <- readRDS(file.path(res_root, "dds_full_transcriptome.rds"))
vsd <- vst(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = c("genotype", "treatment", "timepoint_h"),
               returnData = TRUE)
pct <- attr(pca, "percentVar")
saved <- read.csv(file.path(res_root, "pca_data_full.csv"),
                  stringsAsFactors = FALSE)
m <- match(saved$sample_id, rownames(pca))
stopifnot(!anyNA(m))
maxdiff <- max(abs(saved$PC1 - pca$PC1[m]), abs(saved$PC2 - pca$PC2[m]))
cat("PCA percentVar PC1", pct[1], "PC2", pct[2],
    "; max |coord diff| vs saved csv:", maxdiff, "\n")
write.csv(data.frame(PC = c("PC1", "PC2"), percent_var = 100 * pct[1:2],
                     max_coord_diff_vs_saved = maxdiff),
          file.path(res_root, "pca_percent_var_full.csv"), row.names = FALSE)
cat("lfcShrink ashr done ->", out_root, "\n")
