# After run_nfcore.sh: compare our salmon gene counts with the GEO counts.
#   Rscript nextflow/compare_counts.R
#
# Matching is by gene symbol (salmon reports GENCODE gene IDs and names,
# GEO reports Entrez IDs and symbols). For each of the 4 samples we report
# the Spearman correlation of log counts over genes present in both, and
# how many GEO genes salmon also detects. A high correlation (> 0.9) means
# the published counts are trustworthy for the main analysis.

proj <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), ".."))
setwd(proj)

runs <- read.csv("nextflow/sra_runs.csv")
sal <- read.delim("nextflow/out/rnaseq/salmon/salmon.merged.gene_counts.tsv", check.names = FALSE)
geo <- read.delim("data/processed/counts.tsv", check.names = FALSE)
genes <- read.delim("data/processed/genes.tsv", colClasses = "character")
geo$symbol <- genes$symbol[match(geo$entrez_id, genes$entrez_id)]

sal_sym <- rowsum(as.matrix(sal[, -(1:2)]), sal$gene_name)
out <- do.call(rbind, lapply(intersect(colnames(sal_sym), runs$run), function(r) {
  gsm <- runs$gsm[runs$run == r]
  common <- intersect(geo$symbol, rownames(sal_sym))
  g <- tapply(geo[[gsm]], geo$symbol, sum)[common]
  s <- sal_sym[common, r]
  data.frame(run = r, gsm = gsm, genes_compared = length(common),
             spearman_log = round(cor(log1p(g), log1p(s), method = "spearman"), 3))
}))
print(out)
write.table(out, "results/tables/nfcore_vs_geo_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
