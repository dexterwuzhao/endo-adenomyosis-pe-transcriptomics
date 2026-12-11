# 04b_pe_decidua_annotate_pseudobulk.R
# Purpose: Annotate Yang 2023 PE decidua scRNA-seq clusters, exclude RBCs & Fetal EVT for maternal-lineage analysis,
#          run donor-level compositional test (speckle::propeller) and donor-level pseudobulk DE (edgeR QL F-test)
#          across all major maternal compartments (dSC, dFB_MyoFB, Perivascular, Endothelial, dMac, dNK, dT, Glandular_Epi).

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(Matrix)
  library(speckle)
  library(edgeR)
  library(limma)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
seu <- readRDS(file.path(proj, "data/processed/Yang2023_PE_decidua_integrated.rds"))

# Clean, marker-verified cluster annotation (from results/qc/Yang2023_cluster_canonical_markers.csv & FindAllMarkers)
cl_map <- c(
  "0"  = "dSC1",
  "1"  = "Endothelial",
  "2"  = "dMac",
  "3"  = "RBC",
  "4"  = "dFB_MyoFB",
  "5"  = "dT",
  "6"  = "dNK",
  "7"  = "dSC2",
  "8"  = "EVT_Fetal",
  "9"  = "Glandular_Epi",
  "10" = "Perivascular",
  "11" = "Prolif_Lymph",
  "12" = "Plasma_B",
  "13" = "Mast"
)
seu$cell_type <- unname(cl_map[as.character(seu$seurat_clusters)])
seu$lineage <- ifelse(seu$cell_type %in% c("dSC1", "dSC2"), "dSC", seu$cell_type)

# Save annotated object
saveRDS(seu, file.path(proj, "data/processed/Yang2023_PE_decidua_annotated.rds"))

# 1. Donor-level cell count matrix (QC transparency)
ct_tab <- table(seu$sample_id, seu$cell_type)
write.csv(as.data.frame.matrix(ct_tab), file.path(proj, "results/qc/Yang2023_donor_celltype_counts.csv"))
cat("=== Donor x Cell Type Counts ===\n")
print(ct_tab)

# 2. Maternal-only Compositional Analysis via propeller (excluding RBCs and Fetal EVT!)
# QC Sensitivity: deci1_NM has 0 dSC1/dSC2 (pure blood/immune outlier), so run BOTH full (N=5v3) and clean (excl deci1_NM, N=4v3)!
mat_seu <- subset(seu, subset = !(cell_type %in% c("RBC", "EVT_Fetal")))
cat("\nMaternal cells retained (excluding RBC & EVT):", ncol(mat_seu), "\n")
prop_res_all <- propeller(clusters = mat_seu$cell_type, sample = mat_seu$sample_id, group = mat_seu$condition, transform = "logit")
write.csv(prop_res_all, file.path(proj, "results/tables/Yang2023_propeller_maternal_all8.csv"))

mat_clean <- subset(mat_seu, subset = sample_id != "deci1_NM")
prop_res_clean <- propeller(clusters = mat_clean$cell_type, sample = mat_clean$sample_id, group = mat_clean$condition, transform = "logit")
write.csv(prop_res_clean, file.path(proj, "results/tables/Yang2023_propeller_maternal_clean7.csv"))
cat("\n=== Maternal Compositional Analysis (CLEAN N=4 NM vs 3 PE, excluding stromal-absent outlier deci1_NM) ===\n")
print(prop_res_clean[, c("PropMean.Normal", "PropMean.PE", "PropRatio", "Tstatistic", "P.Value", "FDR")])

# 3. Donor-level Pseudobulk DE (edgeR QL F-test) per major maternal lineage (clean 7 donors, >= 15 cells/donor in >= 3 NM & >= 2 PE)
target_lineages <- c("dSC", "dFB_MyoFB", "Perivascular", "Endothelial", "dMac", "dNK", "dT", "Glandular_Epi")
counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")

pb_results <- list()
pb_summary <- list()

for (lin in target_lineages) {
  cells_lin <- colnames(seu)[seu$lineage == lin & seu$sample_id != "deci1_NM"]
  meta_lin <- seu@meta.data[cells_lin, , drop = FALSE]
  cell_counts <- table(meta_lin$sample_id)
  keep_samps <- names(cell_counts)[cell_counts >= 15]
  samp_cond <- unique(meta_lin[meta_lin$sample_id %in% keep_samps, c("sample_id", "condition"), drop = FALSE])
  rownames(samp_cond) <- NULL
  n_nm <- sum(samp_cond$condition == "Normal")
  n_pe <- sum(samp_cond$condition == "PE")
  if (n_nm < 3 || n_pe < 2) {
    cat(sprintf("Skipping %s (insufficient clean donors with >=15 cells: NM=%d, PE=%d)\n", lin, n_nm, n_pe))
    next
  }
  # Aggregate raw counts per donor
  pb_mat <- sapply(samp_cond$sample_id, function(sid) {
    cs <- cells_lin[meta_lin$sample_id == sid]
    Matrix::rowSums(counts_mat[, cs, drop = FALSE])
  })
  # Remove mitochondrial & ribosomal genes from DE testing (strict QC since PE samples had higher median MT%)
  pb_mat <- pb_mat[!grepl("^MT-|^RP[SL]", rownames(pb_mat)), , drop = FALSE]

  grp <- factor(samp_cond$condition, levels = c("Normal", "PE"))
  y <- DGEList(counts = pb_mat, group = grp)
  keep_g <- filterByExpr(y, group = grp, min.count = 5)
  y <- y[keep_g, , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- model.matrix(~ grp)
  y <- estimateDisp(y, des)
  fit <- glmQLFit(y, des)
  qlf <- glmQLFTest(fit, coef = "grpPE")
  res <- topTags(qlf, n = Inf)$table
  res$gene <- rownames(res)
  pb_results[[lin]] <- res

  pb_summary[[lin]] <- data.frame(
    lineage = lin, n_NM = n_nm, n_PE = n_pe,
    genes_tested = nrow(res),
    FDR_lt_005 = sum(res$FDR < 0.05),
    FDR_lt_010 = sum(res$FDR < 0.10),
    P_lt_001 = sum(res$PValue < 0.01),
    P_lt_005 = sum(res$PValue < 0.05)
  )
}

pb_sum_df <- bind_rows(pb_summary)
write.csv(pb_sum_df, file.path(proj, "results/tables/Yang2023_pseudobulk_DE_summary.csv"), row.names = FALSE)
saveRDS(pb_results, file.path(proj, "data/processed/Yang2023_pseudobulk_DE_by_lineage.rds"))
cat("\n=== Donor-level Pseudobulk DE Summary (MT genes excluded, edgeR QL F-test) ===\n")
print(pb_sum_df)

# Print top 5 DEGs for lineages with FDR<0.10 or strongest signals
for (lin in names(pb_results)) {
  r <- pb_results[[lin]]
  cat(sprintf("\n--- Top 6 Pseudobulk DEGs in %s ---\n", lin))
  print(head(r[, c("logFC", "logCPM", "PValue", "FDR")], 6))
}
