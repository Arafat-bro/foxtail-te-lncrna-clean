#!/usr/bin/env Rscript
# Foxtail full-transcriptome DESeq2 (19 Dec 2026, Muhammad: no lncRNA-only
# normalization limitation).
# Size factors AND dispersions estimated on the full combined matrix
# (35,761 protein-coding + 2,090 lncRNA transcripts, filtered >=10 total
# count), one DESeq() run; TE-lncRNA / broader lncRNA / protein-coding
# results are subsets of that single model. Per-timepoint models reuse
# full-transcriptome size factors (subset) with dispersions re-estimated
# on the full matrix at that timepoint.
# lfcShrink: ashr for arbitrary contrasts when installed; otherwise
# unshrunk LFC labelled none_unshrunk. Install: BiocManager::install("ashr")
# No batch term: sequencing run batch confounded with treatment (limitation).
# Usage: Rscript deseq2_full.R <matrices_dir> <samples.csv> <outdir> <te_ids.txt> <lnc_ids.txt>
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("usage: deseq2_full.R <matrices_dir> <samples.csv> <outdir> <te_ids> <lnc_ids>")
mat_dir <- args[1]; samples_csv <- args[2]; out_root <- args[3]
te_ids <- readLines(args[4]); lnc_ids <- readLines(args[5])
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
stopifnot(length(te_ids) == 334, length(lnc_ids) == 2090, all(te_ids %in% lnc_ids))

coldata <- read.csv(samples_csv, stringsAsFactors = FALSE, colClasses = "character")
stopifnot(nrow(coldata) == 24, !anyDuplicated(coldata$sample_id))
coldata$genotype <- factor(coldata$genotype, levels = c("JG21", "rdm12"))
coldata$treatment <- factor(coldata$treatment, levels = c("control", "inoculated"))
coldata$timepoint_h <- factor(coldata$timepoint_h, levels = c("12", "24"))
rownames(coldata) <- coldata$sample_id

counts <- read.delim(file.path(mat_dir, "combined_tx_matrix.tsv"),
                     stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(counts) == 37851, !anyDuplicated(counts$transcript_id),
          all(coldata$sample_id %in% colnames(counts)),
          all(lnc_ids %in% counts$transcript_id))
mat <- as.matrix(counts[, coldata$sample_id, drop = FALSE])
rownames(mat) <- counts$transcript_id
stopifnot(!anyNA(mat), all(mat >= 0), all(mat == round(mat)))
storage.mode(mat) <- "integer"

biotype <- ifelse(rownames(mat) %in% te_ids, "TE_lncRNA",
            ifelse(rownames(mat) %in% lnc_ids, "lncRNA_nonTE", "protein_coding"))
keep <- rowSums(mat) >= 10
message("full transcriptome ", nrow(mat), " transcripts, ", sum(keep),
        " with total count >= 10; by biotype kept: ",
        paste(names(table(biotype[keep])), table(biotype[keep]), collapse = " "))
mat_f <- mat[keep, , drop = FALSE]; bio_f <- biotype[keep]

dds <- DESeqDataSetFromMatrix(mat_f, coldata,
                              design = ~ genotype * treatment * timepoint_h)
dds <- DESeq(dds)  # size factors + dispersions on FULL transcriptome
sf <- sizeFactors(dds)
write.csv(data.frame(sample_id = names(sf), size_factor = as.numeric(sf)),
          file.path(out_root, "size_factors_full_transcriptome.csv"), row.names = FALSE)
norm <- counts(dds, normalized = TRUE)
write.csv(data.frame(transcript_id = rownames(norm), biotype = bio_f, norm,
                     check.names = FALSE),
          file.path(out_root, "normalized_counts_full.csv"), row.names = FALSE)
saveRDS(dds, file.path(out_root, "dds_full_transcriptome.rds"))

have_ashr <- requireNamespace("ashr", quietly = TRUE)
message("ashr available: ", have_ashr)

write_subset <- function(res, label, shrunk = NULL) {
  for (setname in c("full", "te_broader", "lnc_broader", "protein_coding")) {
    idx <- switch(setname, full = rep(TRUE, nrow(res)),
                  te_broader = rownames(res) %in% te_ids,
                  lnc_broader = rownames(res) %in% lnc_ids,
                  protein_coding = !(rownames(res) %in% lnc_ids))
    df <- data.frame(transcript_id = rownames(res)[idx],
                     biotype = bio_f[idx], as.data.frame(res)[idx, ],
                     check.names = FALSE)
    df$log2FoldChange_shrunk <- if (is.null(shrunk)) NA_real_ else shrunk[idx]
    df$shrink_method <- if (is.null(shrunk)) "none_unshrunk" else "ashr"
    df <- df[order(df$padj, na.last = TRUE), ]
    d <- file.path(out_root, setname); dir.create(d, showWarnings = FALSE)
    write.csv(df, file.path(d, paste0(label, ".csv")), row.names = FALSE)
    message(setname, " ", label, " padj<0.05: ",
            sum(df$padj < 0.05, na.rm = TRUE), " of ", sum(!is.na(df$padj)), " tested")
  }
}

# LRTs on full model
for (nm in c("interaction_genotype_treatment_lrt", "interaction_threeway_lrt")) {
  reduced <- if (nm == "interaction_genotype_treatment_lrt")
    ~ genotype + treatment + timepoint_h + genotype:timepoint_h + treatment:timepoint_h
  else ~ genotype * treatment + genotype * timepoint_h + treatment * timepoint_h
  write_subset(results(DESeq(dds, test = "LRT", reduced = reduced)), nm)
}

# Per-timepoint contrasts, full matrix, size factors reused
for (tp in c("12", "24")) {
  idx <- coldata$timepoint_h == tp
  sub <- coldata[idx, ]
  sub$group <- factor(paste(sub$genotype, sub$treatment, sep = "_"),
    levels = c("JG21_control", "JG21_inoculated", "rdm12_control", "rdm12_inoculated"))
  d <- DESeqDataSetFromMatrix(mat_f[, idx, drop = FALSE], sub, design = ~ group)
  sizeFactors(d) <- sf[idx]
  d <- DESeq(d)
  stopifnot(isTRUE(all.equal(sizeFactors(d), sf[idx])))
  contrasts <- list(
    JG21_inoc_vs_ctrl = c("group", "JG21_inoculated", "JG21_control"),
    rdm12_inoc_vs_ctrl = c("group", "rdm12_inoculated", "rdm12_control"),
    rdm12_vs_JG21_inoc = c("group", "rdm12_inoculated", "JG21_inoculated"))
  for (nm in names(contrasts)) {
    r <- results(d, contrast = contrasts[[nm]])
    shrunk <- NULL
    if (have_ashr) {
      s <- tryCatch(lfcShrink(d, contrast = contrasts[[nm]], type = "ashr"),
                    error = function(e) NULL)
      if (!is.null(s)) shrunk <- s$log2FoldChange
    }
    write_subset(r, paste0("de_", nm, "_", tp, "h"), shrunk)
  }
  saveRDS(d, file.path(out_root, paste0("dds_full_", tp, "h.rds")))
}

vsd <- vst(dds, blind = FALSE)
pca <- plotPCA(vsd, intgroup = c("genotype", "treatment", "timepoint_h"),
               returnData = TRUE)
pca$sample_id <- rownames(pca)
write.csv(pca, file.path(out_root, "pca_data_full.csv"), row.names = FALSE)
message("DESeq2 full-transcriptome done. Compare TE candidate numbers vs ",
        "deseq2_results_broaderSF/RERUN_COMPARISON.md; batch-confounding ",
        "limitation still applies to treatment effects.")
