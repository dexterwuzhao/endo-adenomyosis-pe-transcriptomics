# 02_bulk_anchor_qc_and_bridge.R
# Purpose: Rigorous QC, differential expression, and cross-disease concordance audit across:
#   1. GSE51981 (Endometriosis secretory eutopic endometrium: Mild vs Moderate/Severe vs Normal; stratified by cycle sub-phase)
#   2. GSE172381 (Non-pregnant secretory endometrium: prior sPE vs Non-sPE Ctrl; batch-adjusted + sub-cohort internal replication)
#   3. GSE94643 (Pregnant sPE vs GA-matched preterm birth controls: Decidua basalis & parietalis, mother-paired)
#   4. GSE60438 (Pregnant PE vs normotensive Decidua basalis, two platforms analyzed independently)
#   5. GSE203507 (EOPE / EOPE+FGR vs GA-matched iPTB controls, RNA-seq)
#   6. GSE75010 (N=330 integrated PE placenta, adjusted for gestational age + maternal age + BMI; EOPE vs LOPE stratified)
# Design principle: Strict QC gates, NO data leakage, report null/weak findings honestly.

set.seed(20261211)
suppressPackageStartupMessages({
  library(GEOquery)
  library(SummarizedExperiment)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(pROC)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(hugene20sttranscriptcluster.db)
  library(hugene10sttranscriptcluster.db)
  library(illuminaHumanv4.db)
  library(illuminaHumanv3.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
dir.create(file.path(proj, "results/qc"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(proj, "results/tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(proj, "data/processed"), showWarnings = FALSE, recursive = TRUE)

collapse_probes <- function(expr_mat, db_pkg, keytype = "PROBEID") {
  syms <- suppressMessages(mapIds(db_pkg, keys = rownames(expr_mat), column = "SYMBOL", keytype = keytype, multiVals = "first"))
  keep <- !is.na(syms) & syms != ""
  mat <- expr_mat[keep, , drop = FALSE]
  s <- syms[keep]
  # Collapse duplicate symbols by highest mean expression (deterministic, standard limma convention)
  ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]
  s <- s[ord]
  dup <- duplicated(s)
  mat <- mat[!dup, , drop = FALSE]
  rownames(mat) <- s[!dup]
  mat
}

cat("Helper functions initialized. Ready for modular execution per completed dataset.\n")
