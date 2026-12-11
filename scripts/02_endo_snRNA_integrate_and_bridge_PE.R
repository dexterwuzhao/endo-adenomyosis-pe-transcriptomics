# 02_endo_snRNA_integrate_and_bridge_PE.R
# Purpose: Merge all QC'd E-MTAB-14039 secretory snRNA-seq per-donor singlet RDS files,
#          Harmony-integrate across donor_id (hardware-safe for 8 GB RAM),
#          inspect canonical HECA markers for clean lineage annotation,
#          then run donor-level compositional testing (propeller) & donor-level pseudobulk DE (edgeR, cycle-adjusted).

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(harmony)
  library(speckle)
  library(edgeR)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
per_dir <- file.path(proj, "data/processed/E_MTAB_14039_per_donor")
rds_files <- list.files(per_dir, pattern = "\\.rds$", full.names = TRUE)
cat("Loading", length(rds_files), "QC'd per-donor snRNA-seq RDS objects...\n")

objs <- lapply(rds_files, readRDS)
meta_check <- bind_rows(lapply(objs, function(o) {
  data.frame(donor_id = o$donor_id[1], disease = o$disease[1], cycle_stage_fine = o$cycle_stage_fine[1], n_nuclei = ncol(o))
}))
print(meta_check)
n_norm <- sum(meta_check$disease == "Normal")
n_endo <- sum(meta_check$disease == "Endo")
cat(sprintf("Total donors: %d (Normal=%d, Endo=%d) | Total nuclei: %d\n",
            nrow(meta_check), n_norm, n_endo, sum(meta_check$n_nuclei)))
stopifnot(n_norm >= 3, n_endo >= 3)

# Merge cleanly (8 GB RAM safe: gc aggressively)
seu <- merge(objs[[1]], y = objs[-1])
rm(objs); gc(verbose = FALSE)

seu$disease <- factor(seu$disease, levels = c("Normal", "Endo"))
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, verbose = FALSE)
seu <- RunHarmony(seu, group.by.vars = "donor_id", dims.use = 1:25, verbose = FALSE)
seu <- FindNeighbors(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.4, verbose = FALSE)
seu <- RunUMAP(seu, reduction = "harmony", dims = 1:25, verbose = FALSE)
seu <- JoinLayers(seu)

# Canonical HECA secretory endometrium markers
endo_markers <- c(
  "DCN","COL1A1","PDGFRA","ESR1","PGR","FOXO1","SCARA5","DIO2","PRL","IGFBP1","DKK1","HAND2", # Stromal (eSF / dSC)
  "ACTA2","MYH11","TAGLN","RGS5","PDGFRB","NOTCH3","PLA2G2A","VCAM1",                         # uSMC / Perivascular / MyoFB
  "PECAM1","VWF","CLDN5","ACKR1","PROX1","EMCN",                                              # Endothelial
  "EPCAM","KRT8","PAEP","GPX3","SPP1","SOX9","PAX8","FOXJ1","PIFO",                           # Epithelial (Glandular / Luminal / Ciliated)
  "GNLY","NKG7","NCAM1","KLRD1","ITGA1","KLRC1",                                              # uNK
  "CD3D","CD3E","IL7R","CD8A",                                                                # T cells
  "CD14","CD68","C1QA","C1QB","CD163","CMKLR1","ITGAM","HLA-DRA","MS4A1"                      # Macrophages / Myeloid / B
)
present_mk <- intersect(endo_markers, rownames(seu))
avg_exp <- AverageExpression(seu, features = present_mk, group.by = "seurat_clusters", layer = "data")$RNA
write.csv(round(as.matrix(avg_exp), 3), file.path(proj, "results/qc/E_MTAB_14039_cluster_canonical_markers.csv"))

# Per-cluster QC audit
qc_cl <- seu@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    n_nuclei = n(),
    n_Norm = sum(disease == "Normal"),
    n_Endo = sum(disease == "Endo"),
    n_donors = n_distinct(donor_id),
    max_donor_frac = round(max(table(donor_id)) / n(), 2),
    med_genes = round(median(nFeature_RNA)),
    med_mt = round(median(percent.mt), 2)
  )
write.csv(qc_cl, file.path(proj, "results/qc/E_MTAB_14039_cluster_QC.csv"), row.names = FALSE)
print(as.data.frame(qc_cl))

saveRDS(seu, file.path(proj, "data/processed/E_MTAB_14039_secretory_integrated.rds"))
cat("Saved E-MTAB-14039 integrated snRNA-seq object successfully!\n")
