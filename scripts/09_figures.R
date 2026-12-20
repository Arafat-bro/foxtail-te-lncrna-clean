# 09_figures.R - Figures 1-5 (plus Figure 6 if validation data exist).
#
# Shared theme (theme_pub) and export helpers are real and used by every
# figure. Figure code that needs inputs not yet produced (gffcompare class
# codes, TE families, cis-proximity results, enrichment) is written as
# working code with TODO markers where the input file must be supplied.
#
# Inputs (project root, default ~/foxtail_te):
#   results/deseq2/pca_data.csv, sample_distance_matrix.csv,
#   de_*.csv, interaction_genotype_treatment_lrt.csv
#   te/te_lncrna_list.tsv, te/te_overlap_summary.tsv
#   assembly/merged.gffcmp.stats (gffcompare class codes)
# Outputs: figures/*.tiff (300 DPI, 85 mm or 170 mm wide)
#
# Run from the project root: Rscript scripts/09_figures.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(readr)
  library(dplyr)
  library(ComplexHeatmap)
  library(EnhancedVolcano)
  library(circlize)
})

root <- Sys.getenv("FOXTAIL_ROOT", unset = "~/foxtail_te")
root <- path.expand(root)
figdir <- file.path(root, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
resdir <- file.path(root, "results", "deseq2")
tedir <- file.path(root, "te")

# --- Shared theme and export helpers (real) ---
theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      text = element_text(family = "Arial", size = base_size),
      panel.grid = element_blank(),
      axis.line = element_line(colour = "black", linewidth = 0.5),
      panel.border = element_blank(),
      axis.ticks = element_line(colour = "black", linewidth = 0.5),
      legend.text = element_text(size = base_size),
      legend.title = element_text(size = base_size),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size)
    )
}

# Export a ggplot to TIFF at 300 DPI, BMC widths.
# width_mm: 85 (single column) or 170 (double column).
save_tiff <- function(plot, filename, width_mm = 85, height_mm = 85) {
  out <- file.path(figdir, filename)
  tiff(out, width = width_mm, height = height_mm, units = "mm",
       res = 300, compression = "lzw")
  print(plot)
  dev.off()
  message("Wrote ", out)
}

# --- Load DESeq2 outputs ---
pca_data <- read_csv(file.path(resdir, "pca_data.csv"), show_col_types = FALSE)
dist_mat <- read.csv(file.path(resdir, "sample_distance_matrix.csv"),
                     row.names = 1, check.names = FALSE)
de_files <- list.files(resdir, pattern = "^de_.*\\.csv$", full.names = TRUE)
de_list <- lapply(de_files, function(f) {
  d <- read.csv(f, row.names = 1)
  d$transcript_id <- rownames(d)
  d$file <- basename(f)
  d
})
de_all <- do.call(rbind, de_list)

# --- Figure 1: study design + QC (PCA and sample distance heatmap) ---
p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2,
                              colour = genotype, shape = treatment)) +
  geom_point(size = 3) +
  labs(x = "PC1", y = "PC2") +
  theme_pub()
save_tiff(p_pca, "fig1_pca.tiff", width_mm = 85, height_mm = 85)

tiff(file.path(figdir, "fig1_distance_heatmap.tiff"),
     width = 170, height = 170, units = "mm", res = 300, compression = "lzw")
Heatmap(as.matrix(dist_mat), name = "Distance",
        col = colorRamp2(c(min(dist_mat), max(dist_mat)), c("white", "steelblue")))
dev.off()
message("Wrote fig1_distance_heatmap.tiff")

# --- Figure 2: lncRNA pipeline + TE content ---
# TODO: supply assembly/merged.gffcmp.stats for the class-code stacked bar.
# The gffcompare stats file lists transcript counts per class code
# (u = intergenic, x = exonic overlap, i = intronic, and so on).
# Parse it into a data frame with columns class_code and n, then plot:
#   ggplot(class_df, aes(x = "merged", y = n, fill = class_code)) +
#     geom_col() + theme_pub()
# TE-family donut and transcript-length violin need the TE family per
# TE-lncRNA (from the TE annotation BED) and the lncRNA lengths
# (from te/te_lncrna_list.tsv plus the merged GTF). TODO markers are left
# where those joins must be added once the annotation is final.
te_list <- read_tsv(file.path(tedir, "te_lncrna_list.tsv"),
                    show_col_types = FALSE)
p_len <- ggplot(te_list, aes(x = class, y = log10(exon_length_bp))) +
  geom_violin() +
  geom_boxplot(width = 0.1) +
  labs(x = "Class", y = "log10 exon length (bp)") +
  theme_pub()
save_tiff(p_len, "fig2_length_violin.tiff", width_mm = 85, height_mm = 85)

# --- Figure 3: DE landscape (volcano, UpSet, top-50 heatmap) ---
# Volcano for one contrast: JG21 inoculated vs control at 12 h.
# TODO: change the file name below if the contrast of interest changes.
de_jg21_12 <- de_all[de_all$file == "de_JG21_inoc_vs_ctrl_12h.csv", ]
p_volc <- EnhancedVolcano(de_jg21_12,
                          lab = de_jg21_12$transcript_id,
                          x = "log2FoldChange", y = "padj",
                          pCutoff = 0.05, FCcutoff = 1,
                          title = "JG21 inoculated vs control, 12 h",
                          subtitle = NULL, caption = NULL)
save_tiff(p_volc, "fig3_volcano_jg21_12h.tiff", width_mm = 170, height_mm = 120)

# TODO: UpSet plot of DE TE-lncRNA sets across the four contrasts
# (JG21 12 h, JG21 24 h, rdm12 12 h, rdm12 24 h). Build a list of
# transcript IDs with padj < 0.05 and |log2FC| > 1 per contrast, then use
# ComplexHeatmap::UpSet.
# TODO: top-50 heatmap of variance-stabilized counts for the most variable
# DE TE-lncRNAs (use results/deseq2/vsd.rds and the DE tables).

# --- Figure 4: genotype x treatment interaction ---
# Scatter of log2FC (JG21 inoc vs control) against log2FC (rdm12 inoc vs
# control) at each timepoint, plus the interaction volcano.
interaction <- read.csv(
  file.path(resdir, "interaction_genotype_treatment_lrt.csv"),
  row.names = 1)
# TODO: join the per-genotype log2FC values from the de_*.csv files into
# one data frame (columns: transcript_id, log2FC_JG21, log2FC_rdm12,
# timepoint) and plot the scatter with a y = x line and theme_pub().
# TODO: interaction volcano from the LRT table above (x = log2FoldChange,
# y = padj) using EnhancedVolcano.
# TODO: circos plot (circlize) of interaction TE-lncRNAs by chromosome
# once genomic positions are joined from the TE-lncRNA GTF.

# --- Figure 5: defense gene association ---
# TODO: cis-proximity results (TE-lncRNA within 10 kb of an annotated
# defense-related gene) must be produced first (bedtools closest against
# the reference GTF, filtered to defense genes). Then plot:
#   - distance density of TE-lncRNA to nearest defense gene
#   - locus views (Gviz or IGV snapshots) for the top 2-3 loci
#   - correlation heatmap of TE-lncRNA vs nearby defense gene expression
#   - clusterProfiler dotplot of enriched GO terms for the nearby genes
# TODO: Figure 6 (validation only): Venn of DE TE-lncRNAs across the
# primary and CRA008114 datasets, log2FC scatter, concordance bar.

message("09_figures done. Figures in ", figdir)
