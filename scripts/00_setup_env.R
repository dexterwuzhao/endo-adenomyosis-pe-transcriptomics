# 00_setup_env.R
# Purpose: Install and verify core CRAN/Bioconductor/GitHub packages for endo_pe_axis
# Hardware target: Apple M1 (aarch64-apple-darwin23), 8 GB RAM, 30 GiB free disk

set.seed(20261211)
options(
  repos = c(CRAN = "https://cloud.r-project.org"),
  pkgType = "both",
  timeout = 600,
  Ncpus = 4
)

proj_dir <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
dir.create(file.path(proj_dir, "logs"), showWarnings = FALSE, recursive = TRUE)

cat("=== Phase 0: Environment Setup ===\n")
cat("R version:", R.version.string, "\n")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", type = "binary")
}
cat("Bioconductor version:", as.character(BiocManager::version()), "\n")

cran_pkgs <- c(
  "dplyr", "tidyr", "readr", "tibble", "stringr", "purrr", "ggplot2",
  "patchwork", "ggrepel", "data.table", "Matrix", "RColorBrewer", "viridis",
  "pheatmap", "harmony", "msigdbr", "pROC", "glmnet", "remotes", "hdf5r", "irlba"
)

bioc_pkgs <- c(
  "edgeR", "DESeq2", "limma", "GEOquery", "scDblFinder", "speckle",
  "UCell", "AUCell", "fgsea", "ComplexHeatmap", "decoupleR", "GSVA",
  "BiocParallel", "SingleCellExperiment", "scater", "scran"
)

install_if_missing_cran <- function(pkgs) {
  miss <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(miss) > 0) {
    cat("Installing CRAN packages:", paste(miss, collapse = ", "), "\n")
    install.packages(miss)
  } else {
    cat("All CRAN packages already installed.\n")
  }
}

install_if_missing_bioc <- function(pkgs) {
  miss <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(miss) > 0) {
    cat("Installing Bioconductor packages:", paste(miss, collapse = ", "), "\n")
    BiocManager::install(miss, update = FALSE, ask = FALSE)
  } else {
    cat("All Bioconductor packages already installed.\n")
  }
}

install_if_missing_cran(cran_pkgs)
install_if_missing_bioc(bioc_pkgs)

# Verify installation status
all_pkgs <- unique(c("Seurat", "SeuratObject", "clusterProfiler", "org.Hs.eg.db", cran_pkgs, bioc_pkgs))
status <- data.frame(
  Package = all_pkgs,
  Installed = all_pkgs %in% rownames(installed.packages()),
  Version = sapply(all_pkgs, function(p) {
    if (p %in% rownames(installed.packages())) as.character(packageVersion(p)) else NA_character_
  }),
  stringsAsFactors = FALSE
)

write.csv(status, file.path(proj_dir, "logs", "phase0_package_versions.csv"), row.names = FALSE)
print(status)

missing_final <- status$Package[!status$Installed]
if (length(missing_final) > 0) {
  cat("WARNING - Missing packages:", paste(missing_final, collapse = ", "), "\n")
} else {
  cat("SUCCESS - All core Phase 0 packages installed and verified!\n")
}

sink(file.path(proj_dir, "logs", "phase0_sessionInfo.txt"))
print(sessionInfo())
sink()
