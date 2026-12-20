# 08_deseq2.R - DESeq2 differential expression for TE-lncRNAs.
#
# Design: full model ~ genotype * treatment * timepoint.
# The genotype x treatment interaction is tested by likelihood ratio test
# (full model vs reduced model without the genotype:treatment term).
# Per-timepoint contrasts (inoculated vs control within each genotype) are
# run on the 12 h and 24 h subsets separately with design ~ genotype * treatment.
#
# Inputs (relative to the project root, default ~/foxtail_te):
#   config/samples.csv (in the repo) and counts/te_lncrna_count_matrix.tsv
# Outputs:
#   results/deseq2/   DE tables, PCA data, sample distance matrix
#
# Run from the project root: Rscript scripts/08_deseq2.R
# (or set FOXTAIL_ROOT to the project root before running.)

suppressPackageStartupMessages({
  library(DESeq2)
  library(readr)
  library(dplyr)
})

root <- Sys.getenv("FOXTAIL_ROOT", unset = "~/foxtail_te")
root <- path.expand(root)
repo <- Sys.getenv("FOXTAIL_REPO", unset = file.path(root, "repo"))
# The sample sheet lives in the repo; if FOXTAIL_REPO is not set, look for
# config/samples.csv next to the script or in the current working directory.
script_arg <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", script_arg[grepl("^--file=", script_arg)])
if (length(script_path) > 0) {
  repo <- dirname(dirname(normalizePath(script_path)))
}
samples_file <- file.path(repo, "config", "samples.csv")
if (!file.exists(samples_file)) {
  samples_file <- "config/samples.csv"
}
counts_file <- file.path(root, "counts", "te_lncrna_count_matrix.tsv")
outdir <- file.path(root, "results", "deseq2")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# --- Load metadata and counts ---
coldata <- read_csv(samples_file, show_col_types = FALSE)
coldata$genotype <- factor(coldata$genotype, levels = c("JG21", "rdm12"))
coldata$treatment <- factor(coldata$treatment, levels = c("control", "inoculated"))
coldata$timepoint_h <- factor(coldata$timepoint_h, levels = c("12", "24"))

counts <- read_tsv(counts_file, show_col_types = FALSE)
count_mat <- as.matrix(counts[, -1])
rownames(count_mat) <- counts$transcript_id
# Reorder count columns to match the sample sheet order.
count_mat <- count_mat[, coldata$sample_id]
stopifnot(all(colnames(count_mat) == coldata$sample_id))
# DESeq2 wants integer counts.
storage.mode(count_mat) <- "integer"

# --- Full model with three-way interaction ---
dds <- DESeqDataSetFromMatrix(
  countData = count_mat,
  colData = coldata,
  design = ~ genotype * treatment * timepoint_h
)
dds <- DESeq(dds)

# Genotype x treatment interaction by likelihood ratio test.
dds_lrt <- DESeq(dds, test = "LRT",
                 reduced = ~ genotype + treatment + timepoint_h +
                   genotype:timepoint_h + treatment:timepoint_h)
res_interaction <- results(dds_lrt)
res_interaction <- res_interaction[order(res_interaction$padj), ]
write.csv(as.data.frame(res_interaction),
          file.path(outdir, "interaction_genotype_treatment_lrt.csv"),
          row.names = TRUE)
message("Interaction test (genotype x treatment, LRT): ",
        sum(res_interaction$padj < 0.05, na.rm = TRUE),
        " TE-lncRNAs at padj < 0.05")

# --- Per-timepoint contrasts ---
# Build a combined group factor (genotype x treatment) so each contrast is a
# simple named comparison. Subset by timepoint first.
for (tp in c("12", "24")) {
  sub_cols <- coldata$timepoint_h == tp
  sub_coldata <- coldata[sub_cols, ]
  sub_coldata$group <- factor(
    paste(sub_coldata$genotype, sub_coldata$treatment, sep = "_"),
    levels = c("JG21_control", "JG21_inoculated",
               "rdm12_control", "rdm12_inoculated")
  )
  dds_tp <- DESeqDataSetFromMatrix(
    countData = count_mat[, sub_cols],
    colData = sub_coldata,
    design = ~ group
  )
  dds_tp <- DESeq(dds_tp)
  for (gt in c("JG21", "rdm12")) {
    res <- results(dds_tp,
                   contrast = c("group",
                                paste0(gt, "_inoculated"),
                                paste0(gt, "_control")))
    res <- res[order(res$padj), ]
    fname <- file.path(outdir, paste0("de_", gt, "_inoc_vs_ctrl_", tp, "h.csv"))
    write.csv(as.data.frame(res), fname, row.names = TRUE)
    message("DE ", gt, " ", tp, "h: ",
            sum(res$padj < 0.05, na.rm = TRUE), " at padj < 0.05")
  }
  # Between-genotype contrast under inoculation (rdm12 vs JG21, inoculated).
  res_g <- results(dds_tp,
                   contrast = c("group", "rdm12_inoculated", "JG21_inoculated"))
  res_g <- res_g[order(res_g$padj), ]
  write.csv(as.data.frame(res_g),
            file.path(outdir, paste0("de_rdm12_vs_JG21_inoc_", tp, "h.csv")),
            row.names = TRUE)
}

# --- PCA and sample distance (for Figure 1) ---
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = c("genotype", "treatment", "timepoint_h"),
                    returnData = TRUE)
write.csv(pca_data, file.path(outdir, "pca_data.csv"), row.names = FALSE)
percent_var <- round(100 * attr(pca_data, "percentVar"))
writeLines(paste0("PC1: ", percent_var[1], "%; PC2: ", percent_var[2], "%"),
           file.path(outdir, "pca_percent_var.txt"))

sample_dists <- dist(t(assay(vsd)))
dist_mat <- as.matrix(sample_dists)
rownames(dist_mat) <- coldata$sample_id
colnames(dist_mat) <- coldata$sample_id
write.csv(dist_mat, file.path(outdir, "sample_distance_matrix.csv"),
          row.names = TRUE)

saveRDS(dds, file.path(outdir, "dds_full.rds"))
saveRDS(vsd, file.path(outdir, "vsd.rds"))
message("08_deseq2 done. Outputs in ", outdir)
