# 01_qc_and_annotate_E_MTAB_14039.R
# Purpose: Per-donor QC, doublet removal (scDblFinder), Harmony integration, canonical endometrial
#          lineage annotation, donor-level compositional analysis (propeller), and donor-level
#          pseudobulk DE (edgeR QL F-test adjusted for cycle_stage_fine) on E-MTAB-14039 secretory snRNA-seq.
# Hardware-safe for 8 GB RAM: extracts one tar.gz at a time, removes temp dir immediately, joins layers cleanly.

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(harmony)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(speckle)
  library(edgeR)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
raw_dir <- file.path(proj, "data/raw/E-MTAB-14039")
manifest <- read.csv(file.path(proj, "data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"), stringsAsFactors = FALSE)

# Include only libraries present & exact expected size on disk
manifest$local_path <- file.path(raw_dir, manifest$file_name)
manifest$present <- file.exists(manifest$local_path) & (file.info(manifest$local_path)$size == manifest$size_bytes)
avail <- manifest[manifest$present, ]
cat(sprintf("Verified local E-MTAB-14039 secretory snRNA-seq donors: %d (Normal=%d, Endometriosis=%d)\n",
            nrow(avail), sum(avail$disease == "normal"), sum(avail$disease == "endometriosis")))
stopifnot(sum(avail$disease == "normal") >= 3, sum(avail$disease == "endometriosis") >= 3)

tmp_root <- file.path(raw_dir, "tmp_extract")
dir.create(tmp_root, showWarnings = FALSE, recursive = TRUE)

qc_rows <- list()
obj_list <- list()

for (i in seq_len(nrow(avail))) {
  r <- avail[i, ]
  sid <- r$sample_id
  cat(sprintf("\n[%d/%d] Processing %s (%s, %s)...\n", i, nrow(avail), sid, r$disease, r$cycle_stage_fine))

  tmp_dir <- file.path(tmp_root, sid)
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
  untar(r$local_path, exdir = tmp_dir)

  mtx_dir <- dirname(list.files(tmp_dir, pattern = "matrix\\.mtx\\.gz$", recursive = TRUE, full.names = TRUE)[1])
  mat <- Read10X(mtx_dir)
  unlink(tmp_dir, recursive = TRUE)

  colnames(mat) <- paste0(r$donor_id, "_", colnames(mat))
  n_raw <- ncol(mat)

  seu <- CreateSeuratObject(counts = mat, project = r$donor_id, min.cells = 3, min.features = 300)
  rm(mat); gc(verbose = FALSE)

  seu$sample_id <- sid
  seu$donor_id <- r$donor_id
  seu$library_id <- r$library_id
  seu$disease <- factor(ifelse(r$disease == "endometriosis", "Endo", "Normal"), levels = c("Normal", "Endo"))
  seu$cycle_stage_fine <- r$cycle_stage_fine
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")

  # snRNA-seq QC thresholds: nFeature 300-8000, nCount >= 500, percent.mt < 5% (appropriate for nuclei)
  keep_qc <- seu$nFeature_RNA >= 300 & seu$nFeature_RNA <= 8000 & seu$nCount_RNA >= 500 & seu$percent.mt < 5
  seu <- subset(seu, cells = colnames(seu)[keep_qc])
  n_qc <- ncol(seu)

  # Per-sample doublet removal
  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce, verbose = FALSE)
  seu$scDblFinder.class <- as.character(sce$scDblFinder.class)
  n_dbl <- sum(seu$scDblFinder.class == "doublet")
  seu <- subset(seu, subset = scDblFinder.class == "singlet")
  n_fin <- ncol(seu)
  rm(sce); gc(verbose = FALSE)

  qc_rows[[i]] <- data.frame(
    sample_id = sid, donor_id = r$donor_id, disease = as.character(seu$disease[1]),
    cycle_stage_fine = r$cycle_stage_fine, raw_nuclei = n_raw, after_qc = n_qc,
    doublets_removed = n_dbl, final_singlets = n_fin,
    median_genes = median(seu$nFeature_RNA), median_umi = median(seu$nCount_RNA),
    median_mt = round(median(seu$percent.mt), 2)
  )
  cat(sprintf("  raw=%d -> QC=%d -> singlets=%d (dbl=%d, med_genes=%.0f, med_mt=%.2f%%)\n",
              n_raw, n_qc, n_fin, n_dbl, median(seu$nFeature_RNA), median(seu$percent.mt)))
  obj_list[[r$donor_id]] <- seu
}
unlink(tmp_root, recursive = TRUE)

qc_df <- bind_rows(qc_rows)
write.csv(qc_df, file.path(proj, "results/qc/E_MTAB_14039_secretory_snRNA_QC.csv"), row.names = FALSE)
print(qc_df)
cat("Total high-quality singlets:", sum(qc_df$final_singlets), "\n")

# Merge, normalize, Harmony integrate across donor_id
seu_all <- merge(obj_list[[1]], y = obj_list[-1])
rm(obj_list); gc(verbose = FALSE)

seu_all <- NormalizeData(seu_all, verbose = FALSE)
seu_all <- FindVariableFeatures(seu_all, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
seu_all <- ScaleData(seu_all, verbose = FALSE)
seu_all <- RunPCA(seu_all, npcs = 30, verbose = FALSE)
seu_all <- RunHarmony(seu_all, group.by.vars = "donor_id", dims.use = 1:25, verbose = FALSE)
seu_all <- FindNeighbors(seu_all, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu_all <- FindClusters(seu_all, resolution = 0.5, verbose = FALSE)
seu_all <- RunUMAP(seu_all, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu_all <- JoinLayers(seu_all)

# Canonical secretory endometrium markers (HECA / Mareckova et al. Nat Genet 2024)
endo_markers <- c(
  "DCN","COL1A1","PDGFRA","ESR1","PGR","FOXO1","SCARA5","DIO2","PRL","IGFBP1","DKK1","HAND2", # Stromal (eSF / dSC)
  "ACTA2","MYH11","TAGLN","RGS5","PDGFRB","NOTCH3",                                           # Smooth muscle / Perivascular (uSMC / PV)
  "PECAM1","VWF","CLDN5","ACKR1","PROX1",                                                     # Endothelial (Vascular / Lymphatic)
  "EPCAM","KRT8","PAEP","GPX3","SPP1","SOX9","FOXJ1","PIFO",                                  # Epithelial (Secretory Glandular / Luminal / Ciliated)
  "GNLY","NKG7","NCAM1","KLRD1","ITGA1",                                                      # uNK
  "CD3D","CD3E","IL7R","CD8A",                                                                # T cells
  "CD14","CD68","C1QA","CD163","CMKLR1","ITGAM","HLA-DRA","MS4A1"                             # Macrophages / Myeloid / B cells
)
present_mk <- intersect(endo_markers, rownames(seu_all))
avg_exp <- AverageExpression(seu_all, features = present_mk, group.by = "seurat_clusters", layer = "data")$RNA
write.csv(round(as.matrix(avg_exp), 3), file.path(proj, "results/qc/E_MTAB_14039_cluster_canonical_markers.csv"))

cat("\nCluster counts by disease:\n")
print(table(seu_all$seurat_clusters, seu_all$disease))

saveRDS(seu_all, file.path(proj, "data/processed/E_MTAB_14039_secretory_integrated.rds"))
cat("Saved E-MTAB-14039 integrated snRNA-seq object successfully!\n")
