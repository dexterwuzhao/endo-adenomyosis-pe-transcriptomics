# 01b_qc_per_donor_E_MTAB_14039.R
# Purpose: Incremental, idempotent per-donor QC + scDblFinder doublet removal for E-MTAB-14039 secretory snRNA-seq.
#          Processes any newly completed & byte-size-verified .tar.gz into a compact clean singlet .rds.
#          Safe for 8 GB RAM (processes 1 donor at a time, frees memory immediately).

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(SingleCellExperiment)
  library(scDblFinder)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
raw_dir <- file.path(proj, "data/raw/E-MTAB-14039")
out_dir <- file.path(proj, "data/processed/E_MTAB_14039_per_donor")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

manifest <- read.csv(file.path(proj, "data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"), stringsAsFactors = FALSE)
manifest$local_path <- file.path(raw_dir, manifest$file_name)
manifest$present <- file.exists(manifest$local_path) & (file.info(manifest$local_path)$size == manifest$size_bytes)
avail <- manifest[manifest$present, ]
cat(sprintf("Byte-verified E-MTAB-14039 donors on disk: %d (Normal=%d, Endometriosis=%d)\n",
            nrow(avail), sum(avail$disease == "normal"), sum(avail$disease == "endometriosis")))

qc_csv <- file.path(proj, "results/qc/E_MTAB_14039_per_donor_QC.csv")
qc_existing <- if (file.exists(qc_csv)) read.csv(qc_csv, stringsAsFactors = FALSE) else data.frame()

tmp_root <- file.path(raw_dir, "tmp_extract")
dir.create(tmp_root, showWarnings = FALSE, recursive = TRUE)

new_rows <- list()
for (i in seq_len(nrow(avail))) {
  r <- avail[i, ]
  rds_path <- file.path(out_dir, paste0(r$donor_id, ".rds"))
  if (file.exists(rds_path) && nrow(qc_existing) > 0 && r$donor_id %in% qc_existing$donor_id) {
    cat(sprintf("  SKIP (already QC'd): %s (%s, %s)\n", r$donor_id, r$disease, r$cycle_stage_fine))
    next
  }
  cat(sprintf("  QC processing %s (%s, %s)...\n", r$donor_id, r$disease, r$cycle_stage_fine))
  tmp_dir <- file.path(tmp_root, r$donor_id)
  unlink(tmp_dir, recursive = TRUE)
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
  untar(r$local_path, exdir = tmp_dir)

  mtx_dir <- dirname(list.files(tmp_dir, pattern = "matrix\\.mtx\\.gz$", recursive = TRUE, full.names = TRUE)[1])
  mat <- Read10X(mtx_dir)
  unlink(tmp_dir, recursive = TRUE)

  colnames(mat) <- paste0(r$donor_id, "_", colnames(mat))
  n_raw <- ncol(mat)

  seu <- CreateSeuratObject(counts = mat, project = r$donor_id, min.cells = 3, min.features = 300)
  rm(mat); gc(verbose = FALSE)

  seu$sample_id <- r$sample_id
  seu$donor_id <- r$donor_id
  seu$library_id <- r$library_id
  seu$disease <- ifelse(r$disease == "endometriosis", "Endo", "Normal")
  seu$cycle_stage_fine <- r$cycle_stage_fine
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu[["percent.rb"]] <- PercentageFeatureSet(seu, pattern = "^RP[SL]")

  keep_qc <- seu$nFeature_RNA >= 300 & seu$nFeature_RNA <= 8000 & seu$nCount_RNA >= 500 & seu$percent.mt < 5
  seu <- subset(seu, cells = colnames(seu)[keep_qc])
  n_qc <- ncol(seu)

  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce, verbose = FALSE)
  seu$scDblFinder.class <- as.character(sce$scDblFinder.class)
  n_dbl <- sum(seu$scDblFinder.class == "doublet")
  seu <- subset(seu, subset = scDblFinder.class == "singlet")
  n_fin <- ncol(seu)
  rm(sce); gc(verbose = FALSE)

  saveRDS(seu, rds_path)
  new_rows[[r$donor_id]] <- data.frame(
    sample_id = r$sample_id, donor_id = r$donor_id, disease = ifelse(r$disease == "endometriosis", "Endo", "Normal"),
    cycle_stage_fine = r$cycle_stage_fine, raw_nuclei = n_raw, after_qc = n_qc,
    doublets_removed = n_dbl, final_singlets = n_fin,
    median_genes = median(seu$nFeature_RNA), median_umi = median(seu$nCount_RNA),
    median_mt = round(median(seu$percent.mt), 2),
    stringsAsFactors = FALSE
  )
  cat(sprintf("    raw=%d -> QC=%d -> singlets=%d (dbl=%d, med_genes=%.0f, med_mt=%.2f%%)\n",
              n_raw, n_qc, n_fin, n_dbl, median(seu$nFeature_RNA), median(seu$percent.mt)))
  rm(seu); gc(verbose = FALSE)
}
unlink(tmp_root, recursive = TRUE)

qc_all <- bind_rows(qc_existing, bind_rows(new_rows)) %>% distinct(donor_id, .keep_all = TRUE)
write.csv(qc_all, qc_csv, row.names = FALSE)
cat("\n=== Cumulative E-MTAB-14039 Per-Donor QC Summary ===\n")
print(qc_all)
cat(sprintf("Total QC'd donors: %d (Normal=%d, Endo=%d) | Total singlets: %d\n",
            nrow(qc_all), sum(qc_all$disease == "Normal"), sum(qc_all$disease == "Endo"), sum(qc_all$final_singlets)))
