# Step 4: which biological processes change in dengue?
#   Rscript scripts/04_enrichment.R
#
# Two complementary methods
# -------------------------
# 1. GSEA (gene set enrichment analysis) with fgsea on the MSigDB Hallmark
#    sets. It uses every tested gene, ranked by the DESeq2 Wald statistic,
#    so it does not depend on an arbitrary significance cut-off.
# 2. Over-representation analysis (ORA) of GO Biological Process terms with
#    clusterProfiler, run separately for up- and down-regulated genes.
#    The background ("universe") is every gene that was tested, not the
#    whole genome. Using the whole genome would inflate significance,
#    because untested genes could never have been called.

suppressPackageStartupMessages({
  .libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
  library(fgsea)
  library(msigdbr)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(ggplot2)
})
set.seed(1)

proj <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
setwd(proj)

tab <- read.delim("data/processed/deseq2_dengue_vs_healthy_all.tsv", colClasses = c(entrez_id = "character"))
tab <- tab[!is.na(tab$stat), ]

# ---- 1. Hallmark GSEA ----------------------------------------------------
hm <- tryCatch(msigdbr(species = "Homo sapiens", collection = "H"),
               error = function(e) msigdbr(species = "Homo sapiens", category = "H"))
id_col <- intersect(c("ncbi_gene", "entrez_gene"), names(hm))[1]
pathways <- split(as.character(hm[[id_col]]), hm$gs_name)

ranks <- setNames(tab$stat, tab$entrez_id)
ranks <- sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)

gsea <- fgsea(pathways, ranks, minSize = 15, maxSize = 500)
gsea <- gsea[order(gsea$padj), ]
gsea_out <- data.frame(
  pathway = sub("^HALLMARK_", "", gsea$pathway),
  NES = round(gsea$NES, 2), padj = signif(gsea$padj, 3), size = gsea$size,
  leading_edge_top10 = sapply(gsea$leadingEdge, function(x) {
    paste(mapIds(org.Hs.eg.db, head(x, 10), "SYMBOL", "ENTREZID"), collapse = ",")
  })
)
write.table(gsea_out, "results/tables/gsea_hallmark.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

sig_g <- gsea_out[gsea_out$padj < 0.05, ]
sig_g <- head(sig_g[order(-abs(sig_g$NES)), ], 20)
if (nrow(sig_g)) {
  sig_g$pathway <- factor(sig_g$pathway, levels = sig_g$pathway[order(sig_g$NES)])
  p <- ggplot(sig_g, aes(NES, pathway, fill = NES > 0)) +
    geom_col() +
    scale_fill_manual(values = c(`TRUE` = "#C44E52", `FALSE` = "#4C72B0"),
                      labels = c(`TRUE` = "Higher in dengue", `FALSE` = "Lower in dengue")) +
    labs(x = "Normalised enrichment score (NES)", y = NULL, fill = NULL,
         title = "Hallmark gene sets changed in dengue (GSEA, padj < 0.05)") +
    theme_bw() + theme(legend.position = "bottom")
  ggsave("results/figures/gsea_hallmark.png", p, width = 7.5, height = 6, dpi = 150)
}
cat(sprintf("Hallmark sets with padj < 0.05: %d\n", sum(gsea_out$padj < 0.05)))

# ---- 2. GO Biological Process ORA -----------------------------------------
universe <- tab$entrez_id
ora <- function(ids, label) {
  if (length(ids) < 10) return(NULL)
  e <- enrichGO(ids, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP",
                universe = universe, pvalueCutoff = 0.05, qvalueCutoff = 0.05, readable = TRUE)
  if (is.null(e) || nrow(as.data.frame(e)) == 0) return(NULL)
  e <- simplify(e, cutoff = 0.7)  # merge near-duplicate GO terms
  df <- as.data.frame(e)
  df$direction <- label
  df
}
up <- ora(tab$entrez_id[tab$direction == "up"], "up")
down <- ora(tab$entrez_id[tab$direction == "down"], "down")
go <- rbind(up, down)
if (!is.null(go)) {
  keep_cols <- c("direction", "ID", "Description", "GeneRatio", "BgRatio", "p.adjust", "geneID")
  write.table(go[, keep_cols], "results/tables/go_bp_ora.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

  top <- do.call(rbind, lapply(split(go, go$direction), function(d) head(d[order(d$p.adjust), ], 10)))
  top$ratio <- sapply(strsplit(top$GeneRatio, "/"), function(x) as.numeric(x[1]) / as.numeric(x[2]))
  top$Description <- factor(top$Description, levels = unique(top$Description[order(top$direction, top$ratio)]))
  p2 <- ggplot(top, aes(ratio, Description, size = Count, colour = p.adjust)) +
    geom_point() + facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
    scale_colour_gradient(low = "#C44E52", high = "#4C72B0") +
    labs(x = "Gene ratio", y = NULL, title = "Top GO Biological Process terms (ORA)") +
    theme_bw()
  ggsave("results/figures/go_bp_ora.png", p2, width = 8.5, height = 7, dpi = 150)
}
cat(sprintf("GO BP terms: up %d, down %d\n",
            if (is.null(up)) 0 else nrow(up), if (is.null(down)) 0 else nrow(down)))
cat("Done.\n")
