# Install the R packages used in this project (run once).
#   Rscript scripts/00_install_r_packages.R
#
# CRAN packages: plotting and data handling.
# Bioconductor packages: DESeq2 (differential expression), apeglm (fold-change
# shrinkage), org.Hs.eg.db (gene annotation), clusterProfiler (GO enrichment),
# fgsea + msigdbr (gene set enrichment with MSigDB Hallmark sets).

# Prefer ready-made binaries, but allow source-only data packages
# (org.Hs.eg.db, GO.db), which need no compiling.
options(repos = c(CRAN = "https://cloud.r-project.org"),
        install.packages.compile.from.source = "never")

lib <- Sys.getenv("R_LIBS_USER")
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

cran <- c("BiocManager", "ggplot2", "ggrepel", "pheatmap", "msigdbr", "data.table")
bioc <- c("DESeq2", "apeglm", "org.Hs.eg.db", "clusterProfiler", "fgsea")

need_cran <- setdiff(cran, rownames(installed.packages()))
if (length(need_cran)) install.packages(need_cran, lib = lib)

need_bioc <- setdiff(bioc, rownames(installed.packages()))
if (length(need_bioc)) BiocManager::install(need_bioc, lib = lib, update = FALSE, ask = FALSE)

# Check every package actually loads (a dependency can fail silently)
broken <- Filter(function(p) !requireNamespace(p, quietly = TRUE), c(cran, bioc))
if (length(broken)) stop("Cannot load: ", paste(broken, collapse = ", "), ". Re-run this script.")
cat("All packages installed.\n")
