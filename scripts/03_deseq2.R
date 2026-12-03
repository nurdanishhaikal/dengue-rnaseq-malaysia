# Step 3: quality control and differential expression with DESeq2.
#   Rscript scripts/03_deseq2.R
#
# Choices and why
# ---------------
# - Counts: the GEO files hold RSEM expected counts (not whole numbers).
#   DESeq2 models whole-number counts, so they are rounded. This is the usual
#   approach when only RSEM output is available.
# - Pre-filter: keep genes with at least 10 reads in at least 10 samples
#   (10 = size of the smallest main group). Genes that are almost never seen
#   carry no information and only add multiple-testing burden.
# - Main design: ~ condition (dengue vs healthy), healthy as reference.
#   The 3 severe cases are too few for their own reliable test, so dengue
#   pools warning-signs and severe. A second model (~ group) is fitted only
#   to report how many genes change per group, as a supporting result.
# - QC: variance-stabilising transform (VST, blind) for PCA and a
#   sample-to-sample distance heatmap, to spot outliers or hidden structure
#   before trusting any test.
# - Effect sizes: log2 fold changes shrunk with apeglm, so genes with low
#   counts do not show huge, noisy fold changes. P-values come from the
#   Wald test with Benjamini-Hochberg adjustment (padj).
# - "Differentially expressed" = padj < 0.05 and |shrunken log2FC| > 1
#   (at least 2-fold), from config/project.yml.

suppressPackageStartupMessages({
  .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})
set.seed(1)

proj <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
setwd(proj)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

padj_cut <- 0.05
lfc_cut <- 1

# ---- Load ---------------------------------------------------------------
counts <- read.delim("data/processed/counts.tsv", check.names = FALSE)
rownames(counts) <- counts$entrez_id
counts$entrez_id <- NULL
counts <- round(as.matrix(counts))
storage.mode(counts) <- "integer"

genes <- read.delim("data/processed/genes.tsv", colClasses = "character")
rownames(genes) <- genes$entrez_id

samples <- read.csv("data/processed/samples.csv", check.names = FALSE)
rownames(samples) <- samples$gsm
samples <- samples[colnames(counts), ]
stopifnot(identical(rownames(samples), colnames(counts)))
samples$condition <- factor(samples$condition, levels = c("healthy", "dengue"))
samples$group <- factor(samples$group, levels = c("healthy", "warning_signs", "severe"))
samples$label <- sub("Blood sample from ", "", samples$title)

# ---- Filter -------------------------------------------------------------
keep <- rowSums(counts >= 10) >= 10
cat(sprintf("Genes kept after filter: %d of %d\n", sum(keep), nrow(counts)))

# ---- Main model ---------------------------------------------------------
dds <- DESeqDataSetFromMatrix(counts[keep, ], samples, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)

# ---- QC ----------------------------------------------------------------
vsd <- vst(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = "group", returnData = TRUE, ntop = 500)
pv <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, colour = group)) +
  geom_point(size = 3) +
  scale_colour_manual(values = c(healthy = "#4C72B0", warning_signs = "#DD8452", severe = "#C44E52"),
                      labels = c("Healthy", "Dengue with warning signs", "Severe dengue")) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)"), colour = NULL,
       title = "PCA of the 500 most variable genes (VST)") +
  theme_bw() + theme(legend.position = "bottom")
ggsave("results/figures/pca.png", p, width = 6.5, height = 5.5, dpi = 150)

d <- as.matrix(dist(t(assay(vsd))))
rownames(d) <- colnames(d) <- samples$label
ann <- data.frame(group = samples$group, row.names = samples$label)
ann_col <- list(group = c(healthy = "#4C72B0", warning_signs = "#DD8452", severe = "#C44E52"))
png("results/figures/sample_distances.png", width = 1300, height = 1150, res = 150)
pheatmap(d, annotation_row = ann, annotation_col = ann, annotation_colors = ann_col,
         show_colnames = FALSE, fontsize_row = 7, main = "Sample-to-sample distances (VST)")
dev.off()

# ---- Results: dengue vs healthy ----------------------------------------
res <- results(dds, contrast = c("condition", "dengue", "healthy"), alpha = padj_cut)
shr <- lfcShrink(dds, coef = "condition_dengue_vs_healthy", type = "apeglm", quiet = TRUE)

tab <- data.frame(
  entrez_id = rownames(res),
  symbol = genes[rownames(res), "symbol"],
  baseMean = res$baseMean,
  log2FC = shr$log2FoldChange,
  log2FC_unshrunk = res$log2FoldChange,
  stat = res$stat,
  pvalue = res$pvalue,
  padj = res$padj
)
tab <- tab[order(tab$padj), ]
tab$significant <- !is.na(tab$padj) & tab$padj < padj_cut & abs(tab$log2FC) > lfc_cut
tab$direction <- ifelse(!tab$significant, "ns", ifelse(tab$log2FC > 0, "up", "down"))

dir.create("data/processed", showWarnings = FALSE)
write.table(tab, "data/processed/deseq2_dengue_vs_healthy_all.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
sig <- tab[tab$significant, ]
write.table(sig, "results/tables/deg_dengue_vs_healthy.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

n_up <- sum(sig$direction == "up"); n_down <- sum(sig$direction == "down")
cat(sprintf("Dengue vs healthy: %d up, %d down (padj < %.2f, |log2FC| > %g)\n", n_up, n_down, padj_cut, lfc_cut))

# ---- Volcano ------------------------------------------------------------
tab$neglog10 <- -log10(pmax(tab$padj, 1e-300))
lab <- head(tab[tab$significant, ], 20)
v <- ggplot(tab[!is.na(tab$padj), ], aes(log2FC, neglog10, colour = direction)) +
  geom_point(size = 0.8, alpha = 0.6) +
  scale_colour_manual(values = c(up = "#C44E52", down = "#4C72B0", ns = "grey70"),
                      labels = c(up = paste0("Up (", n_up, ")"), down = paste0("Down (", n_down, ")"), ns = "Not significant")) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", colour = "grey40") +
  geom_text_repel(data = lab, aes(label = symbol), size = 3, colour = "black", max.overlaps = 30) +
  labs(x = "log2 fold change (dengue vs healthy, apeglm-shrunk)", y = "-log10 adjusted p-value",
       colour = NULL, title = "Dengue vs healthy blood transcriptome") +
  theme_bw() + theme(legend.position = "bottom")
ggsave("results/figures/volcano.png", v, width = 7, height = 6, dpi = 150)

# ---- Heatmap of top 50 genes -------------------------------------------
top <- head(sig$entrez_id, 50)
if (length(top) >= 2) {
  m <- assay(vsd)[top, ]
  m <- t(scale(t(m)))
  rownames(m) <- genes[top, "symbol"]
  colnames(m) <- samples$label
  ord <- order(samples$group)
  png("results/figures/heatmap_top50.png", width = 1400, height = 1700, res = 150)
  pheatmap(m[, ord], cluster_cols = FALSE, annotation_col = ann, annotation_colors = ann_col,
           show_colnames = FALSE, fontsize_row = 7, main = "Top 50 genes by adjusted p-value (row z-score, VST)")
  dev.off()
}

# ---- Supporting model: each dengue group vs healthy ----------------------
dds_g <- DESeqDataSetFromMatrix(counts[keep, ], samples, design = ~ group)
dds_g <- DESeq(dds_g, quiet = TRUE)
grp_summary <- do.call(rbind, lapply(c("warning_signs", "severe"), function(g) {
  r <- results(dds_g, contrast = c("group", g, "healthy"), alpha = padj_cut)
  s <- !is.na(r$padj) & r$padj < padj_cut & abs(r$log2FoldChange) > lfc_cut
  data.frame(comparison = paste(g, "vs healthy"), n_samples = sum(samples$group == g),
             up = sum(s & r$log2FoldChange > 0), down = sum(s & r$log2FoldChange < 0))
}))

summary_tab <- rbind(
  data.frame(comparison = "dengue (all) vs healthy", n_samples = sum(samples$condition == "dengue"), up = n_up, down = n_down),
  grp_summary
)
summary_tab$note <- "padj < 0.05 and |log2FC| > 1; group rows use unshrunk log2FC"
write.table(summary_tab, "results/tables/deg_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_tab)

# ---- PCA outlier check, written for the report --------------------------
pc_z <- scale(pca$PC1)
far <- pca$name[abs(pc_z) > 3]
cat("Samples > 3 SD from mean on PC1:", if (length(far)) paste(far, collapse = ", ") else "none", "\n")

writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt")
cat("Done.\n")
