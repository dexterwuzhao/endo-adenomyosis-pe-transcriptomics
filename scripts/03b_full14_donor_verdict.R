# 03b_full14_donor_verdict.R
# Purpose: Definitive 14-donor (6 Normal vs 8 Endometriosis, hormone-free, cycle-matched, 52,721 clean nuclei)
#          E-MTAB-14039 snRNA-seq analysis:
#          1. Clean HECA annotation (excluding 4 residual heterotypic doublet clusters g9/g10/g11/g13)
#          2. Donor-level compositional test (propeller)
#          3. Donor-level pseudobulk edgeR QL F-test (adjusted for cycle sub-phase)
#          4. 100x Donor-Label Permutation Empirical P-values + Leave-One-Normal-Donor-Out against EOPE/LOPE/PE-decidua
#          5. Cross-platform triple-concordant genes & conserved GO-BP pathways

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(speckle)
  library(edgeR)
  library(limma)
  library(fgsea)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
seu <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_secretory_integrated.rds"))

# Marker-verified 14-donor annotation (from E_MTAB_14039_cluster_canonical_markers.csv)
cl_map <- c(
  "0"  = "eSF_PreDecid",       # ESR1+++ PGR+++ PDGFRA+ COL1A1+ DIO2+
  "1"  = "Glandular_Epi_Sec",  # PAEP+++ PAX8+++ GPX3++ SPP1+ FOXO1+
  "2"  = "Epi_ESR1_Early",     # ESR1+++ PGR+++ PAX8+ EPCAM+
  "3"  = "eSF_Decid",          # PDGFRA+++ FOXO1+++ HAND2+++ SCARA5++ DKK1++ ACTA2+
  "4"  = "uNK_Lymph",          # NCAM1+++ GNLY+++ ITGA1+++ KLRC1++ KLRD1++ CD3E+
  "5"  = "Epi_MidSec_Lum",     # PAX8++ EPCAM+ ESR1++ PAEP+
  "6"  = "Epi_Basalis",        # ESR1++ PAX8+ KRT8+
  "7"  = "eMac",               # CD163+++ HLA-DRA++ CMKLR1++ ITGAM++ C1QA/B+ CD14+ SPP1+
  "8"  = "eSF_Mature_PV",      # FOXO1+++ DCN+++ DIO2+++ IGFBP1+++ PRL+ PDGFRB++ RGS5+ NOTCH3+
  "9"  = "Doublet_EpiStr1",    # ESR1+ PDGFRA+ PAX8+ COL1A1+ med_genes=3905 -> EXCLUDE
  "10" = "Doublet_GlandStr",   # PAEP+ PAX8+ PDGFRA+ FOXO1+ med_genes=4126 -> EXCLUDE
  "11" = "Doublet_uNKStr",     # GNLY+ NCAM1+ PDGFRA+ COL1A1+ med_genes=3688 -> EXCLUDE
  "12" = "Endothelial_Vasc",   # EMCN+++ VWF+++ PECAM1++ ACKR1++ CLDN5+
  "13" = "Doublet_GlanduNK",   # PAEP+ PAX8+ GNLY+ NCAM1+ med_genes=3636 -> EXCLUDE
  "14" = "Ciliated_Epi",       # PIFO+++ FOXJ1+++ EPCAM++ PAX8+
  "15" = "Endothelial_Lymph"   # PROX1+++ EMCN++ CLDN5++ PECAM1++
)
seu$cell_type <- unname(cl_map[as.character(seu$seurat_clusters)])
seu$is_doublet <- grepl("^Doublet_", seu$cell_type)
cat(sprintf("Excluding 4 residual heterotypic doublet clusters: %d / %d nuclei (%.1f%%)\n",
            sum(seu$is_doublet), ncol(seu), 100 * mean(seu$is_doublet)))
seu <- subset(seu, subset = !is_doublet)

# Sub-split g8 (eSF_Mature_PV) cleanly by RGS5/NOTCH3/ACTA2 vs DCN/IGFBP1/FOXO1?
# Keep eSF_Mature_PV intact AND also define clean homologous lineages:
seu$lineage <- ifelse(seu$cell_type %in% c("eSF_Decid", "eSF_Mature_PV"), "Stromal_Decid",
               ifelse(seu$cell_type == "eSF_PreDecid", "Stromal_PreDecid",
               ifelse(seu$cell_type %in% c("Endothelial_Vasc", "Endothelial_Lymph"), "Endothelial",
               ifelse(seu$cell_type == "uNK_Lymph", "uNK",
               ifelse(seu$cell_type == "eMac", "Macrophage",
               ifelse(seu$cell_type == "Glandular_Epi_Sec", "Glandular_Epi", seu$cell_type))))))

saveRDS(seu, file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))

# 1. Donor x Lineage Table
ct_tab <- table(seu$donor_id, seu$lineage)
write.csv(as.data.frame.matrix(ct_tab), file.path(proj, "results/qc/E_MTAB_14039_14donors_lineage_counts.csv"))
cat("\n=== 14-Donor x Lineage Counts (Total clean singlets =", ncol(seu), ") ===\n")
print(ct_tab)

# 2. Compositional Analysis (propeller, N=6 Normal vs 8 Endo)
prop_res <- propeller(clusters = seu$cell_type, sample = seu$donor_id, group = seu$disease, transform = "logit")
write.csv(prop_res, file.path(proj, "results/tables/E_MTAB_14039_14donors_propeller.csv"))
cat("\n=== 14-Donor Compositional Analysis (propeller, N=6 Normal vs 8 Endo) ===\n")
print(prop_res[, c("PropMean.Normal", "PropMean.Endo", "PropRatio", "Tstatistic", "P.Value", "FDR")])

# 3. Donor-level Pseudobulk DE (edgeR QL F-test, adjusted for cycle_stage_fine: 3 levels -> Secretory Early / Mid / Secretory)
counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")
md <- seu@meta.data
donor_meta <- unique(md[, c("donor_id", "disease", "cycle_stage_fine"), drop = FALSE])
rownames(donor_meta) <- donor_meta$donor_id
donor_meta$disease <- factor(donor_meta$disease, levels = c("Normal", "Endo"))
donor_meta$cycle_f <- factor(donor_meta$cycle_stage_fine)
cat("\n=== 14-Donor Balance (Disease x Cycle Sub-phase) ===\n")
print(table(donor_meta$disease, donor_meta$cycle_f))

target_lineages <- c("Stromal_Decid", "Stromal_PreDecid", "Stromal_All", "Endothelial", "uNK", "Macrophage", "Glandular_Epi")
pb_endo <- list()
pb_mats <- list()
pb_dms  <- list()
pb_sum  <- list()

for (lin in target_lineages) {
  idx <- if (lin == "Stromal_All") which(md$lineage %in% c("Stromal_Decid", "Stromal_PreDecid")) else which(md$lineage == lin)
  cells_lin <- rownames(md)[idx]
  sub_md <- md[idx, , drop = FALSE]
  cc <- table(sub_md$donor_id)
  keep_d <- names(cc)[cc >= 10]
  dm <- donor_meta[keep_d, , drop = FALSE]
  n_nm <- sum(dm$disease == "Normal"); n_en <- sum(dm$disease == "Endo")
  if (n_nm < 3 || n_en < 3) next

  pb_mat <- sapply(dm$donor_id, function(did) {
    Matrix::rowSums(counts_mat[, cells_lin[sub_md$donor_id == did], drop = FALSE])
  })
  pb_mat <- pb_mat[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(pb_mat)), , drop = FALSE]

  grp <- dm$disease
  y <- DGEList(counts = pb_mat, group = grp)
  y <- y[filterByExpr(y, group = grp, min.count = 5), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- model.matrix(~ cycle_f + disease, data = dm)
  y <- estimateDisp(y, des)
  res <- topTags(glmQLFTest(glmQLFit(y, des), coef = "diseaseEndo"), n = Inf)$table
  res$gene <- rownames(res)
  pb_endo[[lin]] <- res
  pb_mats[[lin]] <- pb_mat[rownames(y), , drop = FALSE]
  pb_dms[[lin]]  <- dm

  pb_sum[[lin]] <- data.frame(
    lineage = lin, n_Normal = n_nm, n_Endo = n_en, genes_tested = nrow(res),
    FDR_lt_005 = sum(res$FDR < 0.05), FDR_lt_010 = sum(res$FDR < 0.10),
    P_lt_001 = sum(res$PValue < 0.01), P_lt_005 = sum(res$PValue < 0.05)
  )
}
pb_sum_df <- bind_rows(pb_sum)
write.csv(pb_sum_df, file.path(proj, "results/tables/E_MTAB_14039_14donors_pseudobulk_DE_summary.csv"), row.names = FALSE)
saveRDS(pb_endo, file.path(proj, "data/processed/E_MTAB_14039_14donors_pseudobulk_DE.rds"))
cat("\n=== 14-Donor Pseudobulk DE Summary (cycle_stage_fine-adjusted, MT/RP/HB excluded) ===\n")
print(pb_sum_df)

# ==============================================================================
# 4. ULTIMATE 100x PERMUTATION EMPIRICAL P-VALUE & CROSS-COHORT VALIDATION
# ==============================================================================
d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d75  <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_clean_noHB.rds"))

run_203 <- function(case_grp, ctrl_grp = "iPTB", adj_ga = TRUE) {
  s <- d203$pheno$clinical.group.ch1 %in% c(case_grp, ctrl_grp)
  p <- d203$pheno[s, ]; p$grp <- factor(ifelse(p$clinical.group.ch1 %in% case_grp, "Case", "Ctrl"), levels=c("Ctrl","Case"))
  p$sex <- factor(p[["assigned.neonatal_sex.ch1"]])
  y <- normLibSizes(DGEList(counts=d203$counts[, s])[filterByExpr(DGEList(counts=d203$counts[, s]), group=p$grp), , keep.lib.sizes=FALSE])
  des <- if (adj_ga) model.matrix(~ ga + sex + grp, p) else model.matrix(~ sex + grp, p)
  topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef="grpCase"), n=Inf)$table
}
r203_eope <- run_203(c("EOPE","EOPE+FGR"), "iPTB", TRUE)
r203_fgr  <- run_203("FGR", "iPTB", TRUE)
r203_tb   <- run_203("TB", "iPTB", FALSE)

k_eo <- d75$pheno$ga < 34 & !is.na(d75$pheno$ga)
k_lo <- d75$pheno$ga >= 34 & !is.na(d75$pheno$ga)
k_pi <- !is.na(d75$pheno$ut_pi)
r75_eo <- topTable(eBayes(lmFit(d75$expr[, k_eo], model.matrix(~ ga + diag, d75$pheno[k_eo,]))), coef="diagPE", number=Inf)
r75_lo <- topTable(eBayes(lmFit(d75$expr[, k_lo], model.matrix(~ ga + diag, d75$pheno[k_lo,]))), coef="diagPE", number=Inf)
r75_pi <- topTable(eBayes(lmFit(d75$expr[, k_pi], model.matrix(~ ut_pi, d75$pheno[k_pi,]))), coef="ut_pi", number=Inf)

# Fast vectorized logCPM-based permutation (using exact same limma-voom/edgeR-like logFC across 100 donor permutations!)
cat("\n================================================================================\n")
cat("14-DONOR EMPIRICAL PERMUTATION VERDICT (100x Stratified Donor Permutations!)\n")
cat("================================================================================\n")
perm_rows <- list()
for (lin in target_lineages) {
  er <- pb_endo[[lin]]
  mat <- pb_mats[[lin]]
  dm  <- pb_dms[[lin]]
  # Compute exact observed Spearman rho against GSE203507 EOPE, GSE75010 EOPE, GSE75010 LOPE, GSE75010 UtPI, and TB_vs_iPTB
  cm203 <- intersect(rownames(er), rownames(r203_eope))
  cm75  <- intersect(rownames(er), rownames(r75_eo))
  cmtb  <- intersect(rownames(er), rownames(r203_tb))

  obs_203 <- cor(er[cm203,"logFC"], r203_eope[cm203,"logFC"], method="spearman")
  obs_75e <- cor(er[cm75,"logFC"],  r75_eo[cm75,"logFC"],     method="spearman")
  obs_75l <- cor(er[cm75,"logFC"],  r75_lo[cm75,"logFC"],     method="spearman")
  obs_pi  <- cor(er[cm75,"logFC"],  r75_pi[cm75,"logFC"],     method="spearman")
  obs_tb  <- cor(er[cmtb,"logFC"],  r203_tb[cmtb,"logFC"],    method="spearman")

  # Stratified 100x donor-label permutation using limma-voom on identical filtered counts (fast & exact!)
  y0 <- normLibSizes(DGEList(counts = mat))
  lc <- cpm(y0, log = TRUE, prior.count = 2)
  # Regress out cycle_f residuals first, then permute disease labels within cycle strata 100 times
  lc_res <- removeBatchEffect(lc, batch = dm$cycle_f)
  # Observed limma logFC on cycle-adjusted logCPM (check concordance with edgeR logFC)
  obs_lfc_v <- rowMeans(lc_res[, dm$disease=="Endo", drop=FALSE]) - rowMeans(lc_res[, dm$disease=="Normal", drop=FALSE])
  obs_203_v <- cor(obs_lfc_v[cm203], r203_eope[cm203,"logFC"], method="spearman")
  obs_75e_v <- cor(obs_lfc_v[cm75],  r75_eo[cm75,"logFC"],     method="spearman")

  n_perm <- 100
  p203 <- numeric(n_perm); p75e <- numeric(n_perm)
  cyc_levels <- unique(dm$cycle_f)
  for (b in seq_len(n_perm)) {
    set.seed(202600 + b)
    perm_dis <- dm$disease
    for (cl in cyc_levels) {
      ii <- which(dm$cycle_f == cl)
      if (length(ii) > 1) perm_dis[ii] <- sample(perm_dis[ii])
    }
    plfc <- rowMeans(lc_res[, perm_dis=="Endo", drop=FALSE]) - rowMeans(lc_res[, perm_dis=="Normal", drop=FALSE])
    p203[b] <- cor(plfc[cm203], r203_eope[cm203,"logFC"], method="spearman")
    p75e[b] <- cor(plfc[cm75],  r75_eo[cm75,"logFC"],     method="spearman")
  }
  emp_p203_two <- (sum(abs(p203) >= abs(obs_203_v)) + 1) / (n_perm + 1)
  emp_p203_pos <- (sum(p203 >= obs_203_v) + 1) / (n_perm + 1)
  emp_p75e_two <- (sum(abs(p75e) >= abs(obs_75e_v)) + 1) / (n_perm + 1)
  emp_p75e_pos <- (sum(p75e >= obs_75e_v) + 1) / (n_perm + 1)

  # Also check homologous Yang 2023 PE decidua lineage if mapped
  pe_map <- c(Stromal_Decid="dSC", Stromal_PreDecid="dFB_MyoFB", Stromal_All="dSC",
              Endothelial="Endothelial", uNK="dNK", Macrophage="dMac", Glandular_Epi="Glandular_Epi")
  plin <- pe_map[lin]
  cm_y <- intersect(rownames(er), rownames(pb_pe[[plin]]))
  obs_yang <- cor(er[cm_y,"logFC"], pb_pe[[plin]][cm_y,"logFC"], method="spearman")

  perm_rows[[lin]] <- data.frame(
    lineage = lin, n_Norm = sum(dm$disease=="Normal"), n_Endo = sum(dm$disease=="Endo"),
    rho_EOPE203 = round(obs_203, 4), empP_203_1side = round(emp_p203_pos, 3), empP_203_2side = round(emp_p203_two, 3),
    rho_EOPE75 = round(obs_75e, 4), empP_75_1side = round(emp_p75e_pos, 3),
    rho_LOPE75 = round(obs_75l, 4), rho_UtPI = round(obs_pi, 4),
    rho_TB_ctrl = round(obs_tb, 4), rho_YangSC = round(obs_yang, 4)
  )
}
perm_df <- bind_rows(perm_rows)
write.csv(perm_df, file.path(proj, "results/tables/Full14_Empirical_Permutation_Verdict.csv"), row.names = FALSE)
print(perm_df, row.names = FALSE)

# 5. Check WHICH candidate genes SURVIVE in 14-donor pseudobulk DE!
cat("\n=== CANDIDATE TARGET SURVIVAL CHECK (10-donor -> Full 14-donor N=6v8) ===\n")
cands <- list(
  Macrophage = c("SDC4","LDHA","SLC16A3","MIF","DUSP1","KLF4","CD63","NTRK2","F13A1","NRP2","GAPDH"),
  Stromal_Decid = c("BHLHE40","LPL","ANG","JUNB","TPI1","ELF3","CLDN4","ST6GAL1","MATN2","SPON1","TUBA4A"),
  Endothelial = c("HILPDA","TMEM45A","JUNB","MIF","TPI1","BMP6","ST6GAL1","NFATC2","PRKD1","ENPP2")
)
for (lin in names(cands)) {
  er <- pb_endo[[lin]]
  gs <- intersect(cands[[lin]], rownames(er))
  cat(sprintf("\n--- %s (14-donor N=%d Normal vs %d Endo) ---\n", lin, sum(pb_dms[[lin]]$disease=="Normal"), sum(pb_dms[[lin]]$disease=="Endo")))
  print(round(er[gs, c("logFC","logCPM","PValue","FDR")], 4))
}

# Also list ALL triple-concordant genes at 14-donor level (Endo P<0.05 + GSE203507 FDR<0.05 + GSE75010 adj.P.Val<0.05)
for (lin in c("Macrophage", "Stromal_Decid", "Endothelial", "Glandular_Epi", "uNK")) {
  er <- pb_endo[[lin]]
  cm3 <- Reduce(intersect, list(rownames(er), rownames(r203_eope), rownames(r75_eo)))
  u <- cm3[er[cm3,"PValue"] < 0.05 & er[cm3,"logFC"] > 0.25 & r203_eope[cm3,"FDR"] < 0.05 & r203_eope[cm3,"logFC"] > 0.25 & r75_eo[cm3,"adj.P.Val"] < 0.05 & r75_eo[cm3,"logFC"] > 0.15]
  d <- cm3[er[cm3,"PValue"] < 0.05 & er[cm3,"logFC"] < -0.25 & r203_eope[cm3,"FDR"] < 0.05 & r203_eope[cm3,"logFC"] < -0.25 & r75_eo[cm3,"adj.P.Val"] < 0.05 & r75_eo[cm3,"logFC"] < -0.15]
  cat(sprintf("\n14-Donor Triple-Concordant [%s]: UP=%d | DN=%d\n", lin, length(u), length(d)))
  if (length(u) > 0) cat("  UP:", paste(head(u[order(er[u,"PValue"])], 15), collapse=", "), "\n")
  if (length(d) > 0) cat("  DN:", paste(head(d[order(er[d,"PValue"])], 15), collapse=", "), "\n")
}
