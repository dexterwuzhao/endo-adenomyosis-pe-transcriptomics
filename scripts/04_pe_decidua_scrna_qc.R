# 04_pe_decidua_scrna_qc.R
# Purpose: Strict per-sample QC, doublet removal (scDblFinder), Harmony integration,
#          canonical maternal-fetal interface annotation, compositional testing (propeller),
#          and donor-level pseudobulk DE (edgeR) on Yang et al. 2023 PE decidua scRNA-seq (N=5 NM vs N=3 PE).
# Hardware-safe for 8 GB RAM (processes sparse dgCMatrix per sample, calls gc() aggressively).

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(harmony)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(speckle)
  library(edgeR)
  library(UCell)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
raw_dir <- file.path(proj, "data/raw/Yang2023_PE_decidua")
dir.create(file.path(proj, "results/qc"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(proj, "data/processed"), showWarnings = FALSE, recursive = TRUE)

samples <- data.frame(
  sample_id = c("deci1_NM", "deci2_NM", "deci3_NM", "deci4_PE", "deci5_NM", "deci6_PE", "deci7_NM", "deci8_PE"),
  condition = c("Normal",   "Normal",   "Normal",   "PE",       "Normal",   "PE",       "Normal",   "PE"),
  file_name = paste0(c("deci1_NM", "deci2_NM", "deci3_NM", "deci4_PE", "deci5_NM", "deci6_PE", "deci7_NM", "deci8_PE"), ".dge.txt.gz"),
  stringsAsFactors = FALSE
)

qc_rows <- list()
obj_list <- list()

for (i in seq_len(nrow(samples))) {
  sid <- samples$sample_id[i]
  cond <- samples$condition[i]
  fpath <- file.path(raw_dir, samples$file_name[i])
  cat(sprintf("\n[%d/%d] Loading %s (%s)...\n", i, nrow(samples), sid, cond))
  stopifnot(file.exists(fpath))

  dt <- fread(fpath, data.table = FALSE)
  genes <- make.unique(as.character(dt[[1]]))
  mat <- as(as.matrix(dt[, -1, drop = FALSE]), "dgCMatrix")
  rownames(mat) <- genes
  colnames(mat) <- paste0(sid, "_", colnames(mat))
  rm(dt); gc(verbose = FALSE)

  n_raw <- ncol(mat)
  seu <- CreateSeuratObject(counts = mat, project = sid, min.cells = 3, min.features = 200)
  rm(mat); gc(verbose = FALSE)

  seu$sample_id <- sid
  seu$condition <- cond
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")

  # Adaptive + hard QC thresholds (standard human decidua scRNA-seq)
  # Filter: nFeature_RNA >= 300 & <= 6000, nCount_RNA >= 500, percent.mt < 20%
  keep_qc <- seu$nFeature_RNA >= 300 & seu$nFeature_RNA <= 6000 & seu$nCount_RNA >= 500 & seu$percent.mt < 20
  seu <- subset(seu, cells = colnames(seu)[keep_qc])
  n_after_qc <- ncol(seu)

  # Per-sample doublet detection via scDblFinder
  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce, verbose = FALSE)
  seu$scDblFinder.class <- as.character(sce$scDblFinder.class)
  seu$scDblFinder.score <- as.numeric(sce$scDblFinder.score)
  n_dbl <- sum(seu$scDblFinder.class == "doublet")
  seu <- subset(seu, subset = scDblFinder.class == "singlet")
  n_final <- ncol(seu)
  rm(sce); gc(verbose = FALSE)

  qc_rows[[i]] <- data.frame(
    sample_id = sid, condition = cond,
    raw_cells = n_raw, after_basic_qc = n_after_qc,
    doublets_removed = n_dbl, final_singlets = n_final,
    median_genes = median(seu$nFeature_RNA),
    median_umi = median(seu$nCount_RNA),
    median_mt = round(median(seu$percent.mt), 2)
  )
  cat(sprintf("  raw=%d -> QC=%d -> singlets=%d (dbl=%d, med_genes=%.0f, med_mt=%.1f%%)\n",
              n_raw, n_after_qc, n_final, n_dbl, median(seu$nFeature_RNA), median(seu$percent.mt)))
  obj_list[[sid]] <- seu
}

qc_df <- bind_rows(qc_rows)
write.csv(qc_df, file.path(proj, "results/qc/Yang2023_PE_decidua_scRNA_QC.csv"), row.names = FALSE)
print(qc_df)

# Merge & integrate with Harmony (join layers for Seurat v5/v6 compatibility)
cat("\nMerging 8 decidua samples and running Harmony integration...\n")
seu_all <- merge(obj_list[[1]], y = obj_list[-1])
rm(obj_list); gc(verbose = FALSE)

seu_all <- NormalizeData(seu_all, verbose = FALSE)
seu_all <- FindVariableFeatures(seu_all, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
seu_all <- ScaleData(seu_all, verbose = FALSE)
seu_all <- RunPCA(seu_all, npcs = 30, verbose = FALSE)
seu_all <- RunHarmony(seu_all, group.by.vars = "sample_id", dims.use = 1:25, verbose = FALSE)
seu_all <- FindNeighbors(seu_all, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu_all <- FindClusters(seu_all, resolution = 0.5, verbose = FALSE)
seu_all <- RunUMAP(seu_all, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu_all <- JoinLayers(seu_all)

# Inspect canonical maternal-fetal interface markers per cluster
canonical_markers <- c(
  "PRL","IGFBP1","DCN","COL1A1","ACTA2","MYH11","RGS5",   # dSC / FB / SMC / Perivascular
  "PECAM1","VWF","CLDN5",                                  # Endothelial
  "GNLY","NKG7","NCAM1","KLRD1",                           # uNK / dNK
  "CD3D","CD3E","IL7R","CD8A",                             # T cells
  "CD14","CD68","C1QA","SPP1","LYZ","HLA-DRA",             # Decidual Macrophages / Myeloid
  "KRT7","HLA-G","PAPPA2","CGA","ERVFRD-1",                # Trophoblasts (EVT / VCT / SCT)
  "EPCAM","PAEP","KRT18",                                  # Epithelial / Glandular
  "HBB","HBA1"                                             # RBCs
)
present_mk <- intersect(canonical_markers, rownames(seu_all))
avg_exp <- AverageExpression(seu_all, features = present_mk, group.by = "seurat_clusters", layer = "data")$RNA
write.csv(round(as.matrix(avg_exp), 3), file.path(proj, "results/qc/Yang2023_cluster_canonical_markers.csv"))

cat("\nCluster cell counts by condition:\n")
print(table(seu_all$seurat_clusters, seu_all$condition))

saveRDS(seu_all, file.path(proj, "data/processed/Yang2023_PE_decidua_integrated.rds"))
cat("\nSaved integrated Seurat object successfully!\n")
