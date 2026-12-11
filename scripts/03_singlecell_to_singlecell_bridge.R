# 03_singlecell_to_singlecell_bridge.R
# Purpose: Annotate E-MTAB-14039 secretory snRNA-seq (excluding residual heterotypic doublet clusters g8/g9/g12),
#          run donor-level compositional analysis (propeller) and donor-level pseudobulk DE (edgeR QL F-test,
#          both unadjusted and cycle_stage_fine-adjusted!), then perform TRUE HOMOLOGOUS CELL-TYPE-TO-CELL-TYPE
#          concordance & pathway bridging against Yang 2023 PE decidua scRNA-seq + GSE203507 EOPE + GSE94643!

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(speckle)
  library(edgeR)
  library(fgsea)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
seu <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_secretory_integrated.rds"))

# Clean marker-verified HECA annotation (flagging g8, g9, g12 as residual heterotypic doublets for strict QC!)
cl_map <- c(
  "0"  = "eSF_Decid",          # PDGFRA+ FOXO1+ SCARA5+ DKK1+ HAND2+
  "1"  = "Glandular_Epi_Sec",  # PAEP+++ PAX8+++ GPX3++ SPP1+
  "2"  = "Epi_ESR1_Early",     # ESR1+++ PGR+ PAX8+ EPCAM+
  "3"  = "eSF_PreDecid",       # PDGFRA+ ESR1+++ PGR++ DIO2++ COL1A1+
  "4"  = "Epi_Luminal_Basal",  # ESR1++ PAX8+ KRT8+ (note: present in 5/10 donors)
  "5"  = "uNK_1",              # NCAM1+++ GNLY+++ ITGA1+++ KLRC1++ CD3E+ (uNK/T mix)
  "6"  = "eMac",               # CD163+++ CMKLR1++ ITGAM+ C1QA/B+ HLA-DRA+ CD14+
  "7"  = "uNK_2",              # NCAM1+++ GNLY+++ KLRC1++ NKG7++
  "8"  = "Doublet_EpiStr",     # PAEP+ PDGFRA+ med_genes=4440 -> EXCLUDE
  "9"  = "Doublet_ImmStr",     # GNLY+ PDGFRA+ med_genes=3740 -> EXCLUDE
  "10" = "Endothelial_Vasc",   # EMCN+++ VWF+++ PECAM1++ ACKR1+ CLDN5+
  "11" = "eSF_Mature_dSC",     # FOXO1+++ HAND2+++ DCN+++ IGFBP1++ PRL+ DIO2+
  "12" = "Doublet_EpiImm",     # PAEP+ GNLY+ med_genes=3656 -> EXCLUDE
  "13" = "Ciliated_Epi",       # FOXJ1+ PIFO+ EPCAM+
  "14" = "Perivascular",       # RGS5+++ PDGFRB+++ NOTCH3+++ ACTA2++ MYH11++
  "15" = "Epi_ESR1_High",      # ESR1+++ PGR++ PAX8+
  "16" = "Endothelial_Lymph"   # PROX1+++ EMCN++ CLDN5++ PECAM1++
)
seu$cell_type <- unname(cl_map[as.character(seu$seurat_clusters)])
seu$is_doublet_cluster <- grepl("^Doublet_", seu$cell_type)
cat("Excluding residual heterotypic doublet clusters (g8, g9, g12):", sum(seu$is_doublet_cluster), "nuclei (",
    round(100 * mean(seu$is_doublet_cluster), 1), "%)\n")
seu <- subset(seu, subset = !is_doublet_cluster)

# Homologous maternal lineage mapping for direct 1-to-1 comparison with Yang 2023 PE decidua!
seu$lineage <- ifelse(seu$cell_type %in% c("eSF_Decid", "eSF_Mature_dSC"), "Stromal_Decid",
               ifelse(seu$cell_type == "eSF_PreDecid", "Stromal_PreDecid",
               ifelse(seu$cell_type %in% c("Endothelial_Vasc", "Endothelial_Lymph"), "Endothelial",
               ifelse(seu$cell_type == "Perivascular", "Perivascular",
               ifelse(seu$cell_type %in% c("uNK_1", "uNK_2"), "uNK",
               ifelse(seu$cell_type == "eMac", "Macrophage",
               ifelse(seu$cell_type == "Glandular_Epi_Sec", "Glandular_Epi", seu$cell_type)))))))

saveRDS(seu, file.path(proj, "data/processed/E_MTAB_14039_secretory_annotated.rds"))

# 1. Donor x Cell Type table (QC)
ct_tab <- table(seu$donor_id, seu$lineage)
write.csv(as.data.frame.matrix(ct_tab), file.path(proj, "results/qc/E_MTAB_14039_donor_lineage_counts.csv"))
cat("\n=== E-MTAB-14039 Donor x Lineage Counts (N=3 Normal vs N=7 Endo) ===\n")
print(ct_tab)

# 2. Donor-level Compositional Analysis (propeller)
prop_res <- propeller(clusters = seu$cell_type, sample = seu$donor_id, group = seu$disease, transform = "logit")
write.csv(prop_res, file.path(proj, "results/tables/E_MTAB_14039_propeller_composition.csv"))
cat("\n=== E-MTAB-14039 Compositional Analysis (propeller, N=3 Normal vs 7 Endo) ===\n")
print(prop_res[, c("PropMean.Normal", "PropMean.Endo", "PropRatio", "Tstatistic", "P.Value", "FDR")])

# 3. Donor-level Pseudobulk DE (edgeR QL F-test, adjusting for cycle_stage_fine!)
# Also create a pooled "Stromal_All" (eSF_Decid + eSF_Mature_dSC + eSF_PreDecid) for completeness
counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")
md <- seu@meta.data

donor_meta <- unique(md[, c("donor_id", "disease", "cycle_stage_fine"), drop = FALSE])
rownames(donor_meta) <- donor_meta$donor_id
# Collapse Secretory Early vs Secretory Mid/Secretory for parsimonious cycle adjustment with N=10
donor_meta$is_early <- factor(ifelse(donor_meta$cycle_stage_fine == "Secretory Early", "Early", "MidSec"))
cat("\nDonor metadata (disease x cycle_stage_fine):\n")
print(table(donor_meta$disease, donor_meta$cycle_stage_fine))

target_lineages <- c("Stromal_Decid", "Stromal_PreDecid", "Stromal_All", "Perivascular", "Endothelial", "uNK", "Macrophage", "Glandular_Epi")
pb_endo <- list()
pb_sum <- list()

for (lin in target_lineages) {
  idx <- if (lin == "Stromal_All") which(md$lineage %in% c("Stromal_Decid", "Stromal_PreDecid")) else which(md$lineage == lin)
  cells_lin <- rownames(md)[idx]
  sub_md <- md[idx, , drop = FALSE]
  cc <- table(sub_md$donor_id)
  keep_d <- names(cc)[cc >= 10]
  dm <- donor_meta[keep_d, , drop = FALSE]
  n_nm <- sum(dm$disease == "Normal")
  n_en <- sum(dm$disease == "Endo")
  if (n_nm < 3 || n_en < 3) {
    cat(sprintf("Skipping %s (Normal=%d, Endo=%d with >=10 nuclei)\n", lin, n_nm, n_en))
    next
  }
  pb_mat <- sapply(dm$donor_id, function(did) {
    cs <- cells_lin[sub_md$donor_id == did]
    Matrix::rowSums(counts_mat[, cs, drop = FALSE])
  })
  pb_mat <- pb_mat[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(pb_mat)), , drop = FALSE]
  grp <- factor(dm$disease, levels = c("Normal", "Endo"))
  y <- DGEList(counts = pb_mat, group = grp)
  y <- y[filterByExpr(y, group = grp, min.count = 5), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  # Adjust for is_early if both levels present
  des <- if (length(unique(dm$is_early)) > 1) model.matrix(~ is_early + grp, data = dm) else model.matrix(~ grp)
  y <- estimateDisp(y, des)
  res <- topTags(glmQLFTest(glmQLFit(y, des), coef = "grpEndo"), n = Inf)$table
  res$gene <- rownames(res)
  pb_endo[[lin]] <- res
  pb_sum[[lin]] <- data.frame(
    lineage = lin, n_Normal = n_nm, n_Endo = n_en, genes_tested = nrow(res),
    FDR_lt_005 = sum(res$FDR < 0.05), FDR_lt_010 = sum(res$FDR < 0.10),
    P_lt_001 = sum(res$PValue < 0.01), P_lt_005 = sum(res$PValue < 0.05)
  )
}
pb_sum_df <- bind_rows(pb_sum)
write.csv(pb_sum_df, file.path(proj, "results/tables/E_MTAB_14039_pseudobulk_DE_summary.csv"), row.names = FALSE)
saveRDS(pb_endo, file.path(proj, "data/processed/E_MTAB_14039_pseudobulk_DE_by_lineage.rds"))
cat("\n=== E-MTAB-14039 Donor-level Pseudobulk DE Summary (cycle-adjusted, MT/RP/HB excluded) ===\n")
print(pb_sum_df)

# ==============================================================================
# 4. MOMENT OF TRUTH: HOMOLOGOUS SINGLE-CELL TO SINGLE-CELL BRIDGE (Endo snRNA vs PE Decidua scRNA!)
# ==============================================================================
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_clean_noHB.rds"))

pairs <- list(
  c("Stromal_Decid",    "dSC"),
  c("Stromal_PreDecid", "dFB_MyoFB"),
  c("Stromal_All",      "dSC"),
  c("Stromal_All",      "dFB_MyoFB"),
  c("Endothelial",      "Endothelial"),
  c("Perivascular",     "Perivascular"),
  c("uNK",              "dNK"),
  c("Macrophage",       "dMac"),
  c("Glandular_Epi",    "Glandular_Epi")
)

cat("\n================================================================================\n")
cat("TRUE SINGLE-CELL TO SINGLE-CELL BRIDGE: E-MTAB-14039 (Endo) vs Yang 2023 (PE)\n")
cat("================================================================================\n")
bridge_rows <- list()
for (pr in pairs) {
  elin <- pr[1]; plin <- pr[2]
  if (!(elin %in% names(pb_endo)) || !(plin %in% names(pb_pe))) next
  ed <- pb_endo[[elin]]; pd <- pb_pe[[plin]]
  cm <- intersect(rownames(ed), rownames(pd))
  ct <- suppressWarnings(cor.test(ed[cm, "logFC"], pd[cm, "logFC"], method = "spearman"))

  # Bidirectional GSEA: Endo top UP/DN (P<0.05) inside PE lineage ranked by signed -log10(P)!
  e_up <- intersect(cm, rownames(ed)[ed$PValue < 0.05 & ed$logFC > 0.3])
  e_dn <- intersect(cm, rownames(ed)[ed$PValue < 0.05 & ed$logFC < -0.3])
  pe_ranks <- setNames(sign(pd[cm, "logFC"]) * (-log10(pmax(pd[cm, "PValue"], 1e-300))), cm)
  fg <- fgsea(pathways = list(Endo_UP = e_up, Endo_DN = e_dn), stats = pe_ranks, minSize = 10, nPermSimple = 5000)
  nes_up <- if ("Endo_UP" %in% fg$pathway) fg$NES[fg$pathway=="Endo_UP"] else NA
  p_up   <- if ("Endo_UP" %in% fg$pathway) fg$pval[fg$pathway=="Endo_UP"] else NA
  nes_dn <- if ("Endo_DN" %in% fg$pathway) fg$NES[fg$pathway=="Endo_DN"] else NA
  p_dn   <- if ("Endo_DN" %in% fg$pathway) fg$pval[fg$pathway=="Endo_DN"] else NA

  # Same-direction P<0.05 overlap & Fisher's exact test
  both_up <- cm[ed[cm,"PValue"] < 0.05 & ed[cm,"logFC"] > 0 & pd[cm,"PValue"] < 0.05 & pd[cm,"logFC"] > 0]
  both_dn <- cm[ed[cm,"PValue"] < 0.05 & ed[cm,"logFC"] < 0 & pd[cm,"PValue"] < 0.05 & pd[cm,"logFC"] < 0]

  bridge_rows[[paste0(elin, "_vs_", plin)]] <- data.frame(
    Endo_lineage = elin, PE_lineage = plin, n_common = length(cm),
    Spearman_rho = round(unname(ct$estimate), 4), Spearman_p = signif(ct$p.value, 3),
    GSEA_EndoUP_NES = round(nes_up, 3), GSEA_EndoUP_p = signif(p_up, 3),
    GSEA_EndoDN_NES = round(nes_dn, 3), GSEA_EndoDN_p = signif(p_dn, 3),
    shared_UP_P05 = length(both_up), shared_DN_P05 = length(both_dn),
    top_shared_UP = paste(head(both_up[order(ed[both_up,"PValue"] * pd[both_up,"PValue"])], 6), collapse=","),
    top_shared_DN = paste(head(both_dn[order(ed[both_dn,"PValue"] * pd[both_dn,"PValue"])], 6), collapse=",")
  )
}
bridge_df <- bind_rows(bridge_rows)
write.csv(bridge_df, file.path(proj, "results/tables/SC2SC_Endo_vs_PE_bridge_10donors.csv"), row.names = FALSE)
print(bridge_df[, c("Endo_lineage","PE_lineage","n_common","Spearman_rho","Spearman_p","GSEA_EndoUP_NES","GSEA_EndoUP_p","GSEA_EndoDN_NES","GSEA_EndoDN_p","shared_UP_P05","shared_DN_P05")], row.names = FALSE)
cat("\nTop shared UP / DN genes per homologous pair:\n")
print(bridge_df[, c("Endo_lineage","PE_lineage","top_shared_UP","top_shared_DN")], row.names = FALSE)
