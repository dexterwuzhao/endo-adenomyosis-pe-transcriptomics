# 08b_polish_figure_medical_terminology.R
# Purpose: Replace informal/metaphorical terms ("Trap", "Dead Library", "Two-Hit") in Fig 2, 3, 4, 7
#          with standard medical journal terminology (Human Reproduction style) without changing any data.

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(edgeR)
  library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(ggrepel); library(scales)
})

proj    <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
fig_dir <- file.path(proj, "results/figures")

pd <- readRDS(file.path(proj, "data/processed/Master_13Cohort_PlotData.rds"))
sp <- readRDS(file.path(proj, "data/processed/SecondPass_QC_TwoHit_Data.rds"))

theme_pub <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.3),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text = element_text(face = "bold", size = base_size - 0.5),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30", hjust = 0),
      axis.title = element_text(face = "bold", size = base_size),
      axis.text = element_text(color = "grey15", size = base_size - 1),
      legend.title = element_text(face = "bold", size = base_size - 0.5),
      legend.text = element_text(size = base_size - 1),
      plot.margin = margin(6, 8, 6, 8)
    )
}

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white")
  cat(sprintf("Polished %s [%.1f x %.1f in]\n", name, w, h))
}

# ==============================================================================
# FIG 2: Quantitative Characterisation of Four Major Confounders
# ==============================================================================
df172 <- pd$df172_qc
p172_val <- t.test(sec_clock ~ group, df172)$p.value
p2a <- ggplot(df172, aes(x = subcohort, y = sec_clock, fill = subcohort)) +
  geom_boxplot(alpha = 0.65, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.16, size = 2.0, alpha = 0.85) +
  scale_fill_manual(values = c("Control (PE_Cb)" = "#4575b4", "Control (EP-C)" = "#91bfdb", "Prior sPE" = "#d73027")) +
  labs(title = "A. Confounder 2: GSE172381 Menstrual-Phase Imbalance (n=40)",
       subtitle = sprintf("Non-pregnant prior sPE endometrium: Ctrl=-0.98 vs sPE=+0.65 (P=%.2e)", p172_val),
       x = NULL, y = "Molecular Secretory-Phase Score (Z)") +
  theme_pub(9.5) + theme(legend.position = "none")

df60 <- pd$df60_qc
p2b <- ggplot(df60, aes(x = PC1, y = blood_z, color = ga, shape = group)) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE, color = "grey30", linetype = "dashed", linewidth = 0.6) +
  scale_color_viridis_c(option = "plasma", name = "GA (wks)") +
  scale_shape_manual(values = c("Control" = 16, "PE" = 17), name = "Group") +
  labs(title = "B. Confounder 3: GSE60438 Blood Admixture & GA Disparity (n=77)",
       subtitle = sprintf("PC1 (%.1f%% variance) tracks blood score (r=%.2f); GA 39.2 vs 32.5 wks (P=2.3e-10)",
                          pd$pc1_var60, cor(df60$PC1, df60$blood_z)),
       x = sprintf("Expression PC1 (%.1f%% variance)", pd$pc1_var60), y = "Peripheral Blood / Neutrophil Score (Z)") +
  theme_pub(9.5)

um13 <- pd$um13
p_hsp <- t.test(hsp_all ~ disease, um13)$p.value
p2c <- ggplot(um13, aes(x = sec_clock, y = hsp_all, color = disease, shape = cycle_stage_fine)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_point(size = 3.2, alpha = 0.9) +
  geom_text_repel(aes(label = true_indiv), size = 2.6, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Normal" = "#2b83ba", "Endo" = "#d7191c"), name = "Group") +
  scale_shape_manual(values = c("Secretory Early" = 15, "Secretory" = 16, "Secretory Mid" = 17), name = "Sub-phase") +
  labs(title = "C. Confounder 6: E-MTAB-14039 Heat-Shock Stress Imbalance",
       subtitle = sprintf("13 unique donors: 7-gene HSP score elevated in endometriosis (P=%.4f; clock r=0.09)", p_hsp),
       x = "Whole-Biopsy Secretory-Phase Score (Z)", y = "7-Gene Heat-Shock Score (Z)") +
  theme_pub(9.5)

df244 <- pd$df244_qc %>%
  mutate(qc_clean = ifelse(code == "ADENO2-GEST", "Low-depth library (539 reads)",
                    ifelse(PAEP < 6, "Undifferentiated control (B7-B11)", "Differentiated (PAEP > 6)")))
p2d <- ggplot(df244, aes(x = PAEP, y = MKI67, color = qc_clean, shape = group)) +
  geom_vline(xintercept = 6, linetype = "dashed", color = "grey40") +
  geom_point(size = 3.0, alpha = 0.9) +
  geom_text_repel(data = df244 %>% filter(qc_clean != "Differentiated (PAEP > 6)"),
                  aes(label = code), size = 2.5, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Low-depth library (539 reads)" = "#000000",
                                "Undifferentiated control (B7-B11)" = "#e66101",
                                "Differentiated (PAEP > 6)" = "#1b9e77"), name = "Sample Status") +
  scale_shape_manual(values = c("Ctrl" = 16, "Adeno" = 17), name = "Group") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.14))) +
  labs(title = "D. Confounder 8: GSE244236 Library Depth & Differentiation Batch",
       subtitle = "Excluding ADENO2-GEST (539 reads) and B7-B11 (PAEP<6) reduces DEGs from 676 to 0",
       x = "PAEP Expression (log2 CPM)", y = "MKI67 Expression (log2 CPM)") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub(9.5) + theme(legend.position = "bottom", legend.box = "vertical")

save_fig((p2a | p2b) / (p2c | p2d), "Fig2_Eight_Confounders_Forensics", 13.0, 10.5)

# ==============================================================================
# FIG 3: Attenuation of Unadjusted Correlations After Confounder Control
# ==============================================================================
mm <- pd$mat_master
att_df <- data.frame(
  Case = factor(c(
    "Positive Control:\nGSE203507 EOPE (RNA-seq) vs GSE75010 EOPE (Array)",
    "Confounder 5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 UtPI -> GSE203507 RNA-seq",
    "Confounder 5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 EOPE -> GSE203507 RNA-seq",
    "Confounder 8 (Low-Depth & B7-B11 Batch):\nGSE244236 Gest Organoids vs GSE75010 EOPE (Raw -> PAEP>6)",
    "Confounder 6 (HSP Stress & Dup Donor):\nE-MTAB-14039 eMac vs GSE203507 EOPE (Raw -> Adj)",
    "Confounder 4 (Healthy Control Batch):\nGSE51981 ModSev vs Healthy -> ModSev vs Mild (RNA-seq)"
  ), levels = rev(c(
    "Positive Control:\nGSE203507 EOPE (RNA-seq) vs GSE75010 EOPE (Array)",
    "Confounder 5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 UtPI -> GSE203507 RNA-seq",
    "Confounder 5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 EOPE -> GSE203507 RNA-seq",
    "Confounder 8 (Low-Depth & B7-B11 Batch):\nGSE244236 Gest Organoids vs GSE75010 EOPE (Raw -> PAEP>6)",
    "Confounder 6 (HSP Stress & Dup Donor):\nE-MTAB-14039 eMac vs GSE203507 EOPE (Raw -> Adj)",
    "Confounder 4 (Healthy Control Batch):\nGSE51981 ModSev vs Healthy -> ModSev vs Mild (RNA-seq)"
  ))),
  Before = c(
    mm["PosCtrl: GSE203507 EOPE (RNA-seq)", "GSE75010\nEOPE (<34w)"],
    mm["Trap: GSE78851 Adeno (GPL6244 Same-Plat)", "GSE75010\nUtPI (Doppler)"],
    mm["Trap: GSE78851 Adeno (GPL6244 Same-Plat)", "GSE75010\nEOPE (<34w)"],
    mm["Trap: GSE244236 Org Gest (Incl B7-11/AD2)", "GSE75010\nEOPE (<34w)"],
    mm["Trap: E-MTAB-14039 eMac (Unadj HSP Stress)", "GSE203507\nEOPE (RNA-seq)"],
    mm["Trap: GSE51981 ModSev vs Healthy (Batch)", "GSE75010\nEOPE (<34w)"]
  ),
  After = c(
    mm["PosCtrl: GSE203507 EOPE (RNA-seq)", "GSE75010\nEOPE (<34w)"],
    mm["Trap: GSE78851 Adeno (GPL6244 Same-Plat)", "GSE203507\nEOPE (RNA-seq)"],
    mm["Trap: GSE78851 Adeno (GPL6244 Same-Plat)", "GSE203507\nEOPE (RNA-seq)"],
    mm["Clean Adeno: GSE244236 Org Gest (PAEP>6)", "GSE75010\nEOPE (<34w)"],
    mm["Clean Endo: E-MTAB-14039 eMac (Clk+HSP Adj)", "GSE203507\nEOPE (RNA-seq)"],
    mm["Clean Endo: GSE51981 ModSev vs Mild (Sec)", "GSE203507\nEOPE (RNA-seq)"]
  ),
  is_pos = c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE)
)

p3 <- ggplot(att_df, aes(y = Case)) +
  annotate("rect", xmin = -0.10, xmax = 0.10, ymin = -Inf, ymax = Inf, fill = "grey92", alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
  geom_segment(data = att_df %>% filter(!is_pos),
               aes(x = Before, xend = After, yend = Case),
               arrow = arrow(length = unit(0.22, "cm"), type = "closed"),
               color = "grey35", linewidth = 0.9) +
  geom_point(data = att_df %>% filter(!is_pos), aes(x = Before, color = "Unadjusted / Same-Platform Estimate"), size = 4.2) +
  geom_point(data = att_df %>% filter(!is_pos), aes(x = After,  color = "Confounder-Adjusted / Cross-Platform Estimate"), size = 4.2) +
  geom_point(data = att_df %>% filter(is_pos),  aes(x = Before, color = "Intra-PE Positive Control"), size = 5.0, shape = 18) +
  geom_text(data = att_df %>% filter(!is_pos), aes(x = Before, label = sprintf("%+.3f", Before)),
            nudge_y = 0.28, size = 3.0, fontface = "bold", color = "#b2182b") +
  geom_text(data = att_df %>% filter(!is_pos), aes(x = After, label = sprintf("%+.3f", After)),
            nudge_y = -0.30, size = 3.0, fontface = "bold", color = "#2166ac") +
  geom_text(data = att_df %>% filter(is_pos), aes(x = Before, label = sprintf("Positive Control: %+.3f (1,000x FL empP=0.036)", Before)),
            hjust = 1.06, size = 3.1, fontface = "bold", color = "#1b7837") +
  scale_color_manual(values = c(
    "Unadjusted / Same-Platform Estimate" = "#d6604d",
    "Confounder-Adjusted / Cross-Platform Estimate" = "#2166ac",
    "Intra-PE Positive Control" = "#1b7837"
  ), name = NULL) +
  scale_x_continuous(limits = c(-0.15, 0.52), breaks = seq(-0.1, 0.5, 0.1)) +
  labs(title = "Attenuation of Apparent Cross-Disease Correlations Following Confounder Adjustment",
       subtitle = "Shaded grey band indicates |rho| < 0.10; intra-PE positive control confirms cross-platform sensitivity (+0.398)",
       x = "Whole-Transcriptome Spearman Rank Correlation (rho)", y = NULL) +
  theme_pub(10) + theme(legend.position = "bottom", legend.justification = "center", axis.text.y = element_text(size = 8.7))

save_fig(p3, "Fig3_Before_After_Confounder_Attenuation", 11.4, 6.2)

# ==============================================================================
# FIG 4: Master 15-Cohort Concordance Heatmap & 1,000x Freedman-Lane Permutations
# ==============================================================================
mm_ext <- sp$mm_ext
# Clean row labels ("Trap:" -> "Unadjusted:", "Clean Endo:" -> "Endo:", "Clean Adeno:" -> "Adeno:")
clean_rn <- rownames(mm_ext)
clean_rn <- sub("^Trap: ", "Unadjusted: ", clean_rn)
clean_rn <- sub("^Clean Endo: ", "Endo: ", clean_rn)
clean_rn <- sub("^Clean Adeno: ", "Adeno: ", clean_rn)
rownames(mm_ext) <- clean_rn

sc_mask <- matrix(FALSE, nrow = nrow(mm_ext), ncol = ncol(mm_ext), dimnames = dimnames(mm_ext))
sc_mask["PosCtrl: GSE203507 EOPE (RNA-seq)", "NegCtrl:\nTB vs iPTB"] <- TRUE
sc_mask["PosCtrl: GSE75010 EOPE (<34w Array)", "NegCtrl:\nGSE75010 GA"] <- TRUE
mm_plot <- mm_ext; mm_plot[sc_mask] <- NA

hm_df <- as.data.frame(mm_plot) %>%
  mutate(Row = rownames(mm_plot)) %>%
  pivot_longer(-Row, names_to = "Col", values_to = "rho") %>%
  mutate(is_sc = mapply(function(r, c) sc_mask[r, c], Row, Col))

hm_df$Row <- factor(hm_df$Row, levels = rev(rownames(mm_plot)))
hm_df$Col <- factor(hm_df$Col, levels = colnames(mm_plot))
hm_df$Group <- ifelse(grepl("^PosCtrl", hm_df$Row), "1. Positive Controls",
               ifelse(grepl("^Unadjusted", hm_df$Row), "2. Unadjusted (Confounded)",
               ifelse(grepl("^Endo:", hm_df$Row), "3. Adjusted Endometriosis", "4. Adjusted Adenomyosis")))

p4a <- ggplot(hm_df, aes(x = Col, y = Row, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(is_sc, "SC", ifelse(is.na(rho), "-", sprintf("%+.2f", rho))),
                color = ifelse(!is.na(rho) & abs(rho) > 0.25, "white", "black")),
            size = 2.55, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
                       limits = c(-0.45, 0.68), na.value = "grey90", name = "Spearman\nrho") +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "A. Cross-Cohort Transcriptome Concordance Matrix (15 Human Cohorts)",
       subtitle = "Strong intra-PE replication (+0.26 to +0.68) versus near-zero concordance across confounder-adjusted cohorts",
       x = NULL, y = NULL) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 7.9),
        axis.text.y = element_text(size = 7.9),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 7.9))

perm_map <- c(
  PosCtrl_EOPE203_vs_EOPE75    = "PosCtrl: EOPE203 vs EOPE75",
  Trap_E14_eMac_Unadj          = "Unadjusted: E14 eMac (HSP)",
  Clean_E14_eMac_ClkHSP        = "Adjusted: E14 eMac (Clk+HSP)",
  Clean_GSE130435_SortedMac    = "Adjusted: GSE130435 Sorted Mac",
  Clean_GSE185392_Adeno        = "Adjusted: GSE185392 Adeno",
  Clean_GSE190580_Myo          = "Adjusted: GSE190580 Myometrium"
)
perm_df <- bind_rows(lapply(names(perm_map), function(k) {
  data.frame(
    Contrast = factor(perm_map[[k]], levels = unname(perm_map)),
    null_rho = sp$perm1000[[k]]$null,
    obs_rho  = sp$perm1000[[k]]$obs,
    emp_p    = sp$perm1000[[k]]$emp_p_2side,
    type     = ifelse(grepl("PosCtrl", k), "Positive Control",
               ifelse(grepl("Trap", k), "Unadjusted (Confounded)", "Confounder-Adjusted"))
  )
}))
perm_ann <- perm_df %>% distinct(Contrast, obs_rho, emp_p, type)

p4b <- ggplot(perm_df, aes(x = null_rho)) +
  geom_histogram(bins = 28, fill = "grey78", color = "white", linewidth = 0.2) +
  geom_vline(data = perm_ann, aes(xintercept = obs_rho, color = type), linewidth = 1.05) +
  geom_label(data = perm_ann, aes(x = -Inf, y = Inf, label = sprintf("obs = %+.3f\nempP = %.3f", obs_rho, emp_p), color = type),
             hjust = -0.05, vjust = 1.15, size = 2.65, fontface = "bold", fill = alpha("white", 0.88), show.legend = FALSE) +
  scale_color_manual(values = c("Positive Control" = "#1b7837", "Unadjusted (Confounded)" = "#d73027", "Confounder-Adjusted" = "#2166ac"), name = NULL) +
  facet_wrap(~ Contrast, ncol = 2, scales = "free_y") +
  scale_x_continuous(limits = c(-0.48, 0.52)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(title = "B. 1,000x Freedman-Lane Permutation Tests",
       subtitle = "Covariate-adjusted donor permutations confirm null post-adjustment concordance",
       x = "Permuted Spearman rho", y = "Permutations (n=1,000)") +
  theme_pub(8.6) + theme(legend.position = "bottom")

save_fig(p4a + p4b + plot_layout(widths = c(1.42, 1.0)), "Fig4_Master_15Cohort_Concordance_Permutations", 15.6, 8.3)

# ==============================================================================
# FIG 7: Non-Pregnant Vascular-Mural Receptor Profile & Gestational Emergence
# ==============================================================================
seu_pe <- readRDS(file.path(proj, "data/processed/Yang2023_PE_decidua_annotated.rds"))
seu_pe <- subset(seu_pe, subset = orig.ident != "deci1" & !(cell_type %in% c("RBC", "EVT_Fetal")))
cnt_pe <- LayerData(seu_pe, assay = "RNA", layer = "counts")
md_pe  <- seu_pe@meta.data
donor_qc_rows <- list()
for (lin in c("Endothelial", "Perivascular")) {
  idx <- which(md_pe$cell_type == lin); smd <- md_pe[idx, ]; dons <- sort(unique(smd$sample_id))
  mat <- sapply(dons, function(d) Matrix::rowSums(cnt_pe[, rownames(smd)[smd$sample_id == d], drop = FALSE]))
  lc  <- cpm(normLibSizes(DGEList(counts = mat)), log = TRUE, prior.count = 2)
  gs  <- if (lin == "Endothelial") c("NOSTRIN","ENPP2","FABP5","SPARCL1","APOD","KISS1","CDKN2A") else c("SLN","CXCL14")
  for (g in gs) {
    donor_qc_rows[[paste(lin, g)]] <- data.frame(
      gene = paste0(g, "\n(", ifelse(lin == "Endothelial", "Endoth", "Perivasc"), ")"),
      condition = ifelse(grepl("_PE$", dons), "PE", "Normal"), logCPM = as.numeric(lc[g, dons])
    )
  }
}
donor_qc_df <- bind_rows(donor_qc_rows)
rm(seu_pe, cnt_pe); gc(verbose = FALSE)

th_genes_a <- c("NOSTRIN","NOS3","ENPP2","FABP5","SPARCL1","RXFP1","NPR1","LPAR1","LPAR6",
                "TGFBR2","IL6ST","IL1R1","TNFRSF1A","ROCK1","YAP1","PIEZO1")
gene_cat <- c(
  NOSTRIN="PE Vascular Genes", NOS3="PE Vascular Genes", ENPP2="PE Vascular Genes", FABP5="PE Vascular Genes", SPARCL1="PE Vascular Genes",
  RXFP1="Relaxin / AC-FET", NPR1="Relaxin / AC-FET", LPAR1="Autotaxin-LPA", LPAR6="Autotaxin-LPA",
  TGFBR2="Inflammatory Cytokine", IL6ST="Inflammatory Cytokine", IL1R1="Inflammatory Cytokine", TNFRSF1A="Inflammatory Cytokine",
  ROCK1="Mechanotransduction", YAP1="Mechanotransduction", PIEZO1="Mechanotransduction"
)
ct_keep_a <- c("Endothelial_Vasc", "eSF_Mature_PV", "eSF_Decid", "eMac", "Glandular_Epi_Sec", "uNK_Lymph")
dot_a <- sp$dot_e14 %>%
  filter(gene %in% th_genes_a, cell_type %in% ct_keep_a) %>%
  mutate(
    gene = factor(gene, levels = rev(th_genes_a)),
    cell_type = factor(cell_type, levels = ct_keep_a),
    Category = factor(unname(gene_cat[as.character(gene)]),
                      levels = c("PE Vascular Genes","Relaxin / AC-FET","Autotaxin-LPA","Inflammatory Cytokine","Mechanotransduction"))
  )

p7a <- ggplot(dot_a, aes(x = cell_type, y = gene, size = pct_expr, fill = mean_expr)) +
  geom_point(shape = 21, color = "grey20", stroke = 0.35) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Mean\nlog-expr") +
  scale_size_continuous(range = c(1.2, 7.2), breaks = c(10, 30, 60, 85), name = "% Nuclei") +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  labs(title = "A. Non-Pregnant Endometrial Vascular & Perivascular Receptor Profile",
       subtitle = "E-MTAB-14039 snRNA-seq: Spiral-artery endothelium co-expresses PE-associated vascular genes & upstream receptors",
       x = NULL, y = NULL) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.2),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 7.6))

th_genes_b <- c("NOSTRIN","ENPP2","FABP5","SPARCL1","APOD","CXCL14","KISS1","CDKN2A","SLN")
coh_ord_b  <- c("Yang2023 Endoth","Yang2023 Perivasc","GSE203507 EOPE","GSE75010 EOPE","GSE94643 sPEbas",
                "E14 Endoth (Adj)","E14 dSC (Adj)","E14 eMac (Adj)","GSE51981 Sev","GSE6364 Sec",
                "GSE185392 Adeno","GSE190580 Endo","GSE190580 Myo","GSE244236 Gest")
df7b <- sp$th_df %>%
  filter(gene %in% th_genes_b, cohort %in% coh_ord_b) %>%
  mutate(
    gene = factor(gene, levels = th_genes_b),
    cohort = factor(cohort, levels = rev(coh_ord_b)),
    Domain = ifelse(cohort %in% c("Yang2023 Endoth","Yang2023 Perivasc"), "PE Decidua\n(scRNA)",
             ifelse(cohort %in% c("GSE203507 EOPE","GSE75010 EOPE","GSE94643 sPEbas"), "Bulk PE",
             ifelse(cohort %in% c("E14 Endoth (Adj)","E14 dSC (Adj)","E14 eMac (Adj)","GSE51981 Sev","GSE6364 Sec"),
                    "Endometriosis\n(Non-Preg)", "Adenomyosis\n(Non-Preg)"))),
    Domain = factor(Domain, levels = c("PE Decidua\n(scRNA)", "Bulk PE", "Endometriosis\n(Non-Preg)", "Adenomyosis\n(Non-Preg)")),
    lfc_clip = pmax(pmin(logFC, 4.5), -4.5),
    star = ifelse(!is.na(fdr) & fdr < 0.05, "*", ifelse(!is.na(fdr) & fdr < 0.10, "#", ""))
  )

p7b <- ggplot(df7b, aes(x = gene, y = cohort, fill = lfc_clip)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(is.na(logFC), "-", sprintf("%+.1f%s", logFC, star)),
                color = ifelse(!is.na(logFC) & abs(logFC) > 2.2, "white", "black")),
            size = 2.45, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
                       limits = c(-4.5, 4.5), na.value = "grey90", name = "log2FC") +
  facet_grid(Domain ~ ., scales = "free_y", space = "free_y") +
  labs(title = "B. Selective Gestational Dysregulation of PE Vascular & Perivascular Genes",
       subtitle = "Baseline expression is unaltered before pregnancy (* FDR<0.05, # FDR<0.10) across adjusted cohorts",
       x = NULL, y = NULL) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 8.2),
        axis.text.y = element_text(size = 7.9),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 7.6))

donor_qc_df$gene <- factor(donor_qc_df$gene, levels = c(
  "NOSTRIN\n(Endoth)", "ENPP2\n(Endoth)", "FABP5\n(Endoth)", "SPARCL1\n(Endoth)", "APOD\n(Endoth)",
  "KISS1\n(Endoth)", "CDKN2A\n(Endoth)", "SLN\n(Perivasc)", "CXCL14\n(Perivasc)"
))

p7c <- ggplot(donor_qc_df, aes(x = condition, y = logCPM, fill = condition)) +
  geom_boxplot(alpha = 0.55, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.14, size = 2.1, alpha = 0.9, aes(color = condition)) +
  scale_fill_manual(values = c("Normal" = "#4575b4", "PE" = "#d73027"), name = NULL) +
  scale_color_manual(values = c("Normal" = "#2166ac", "PE" = "#a50026"), name = NULL) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  labs(title = "C. Donor-Level Reproducibility of All Nine PE Vascular & Perivascular Genes in Yang 2023 (n=4 Normal vs 3 PE)",
       subtitle = "All nine endothelial and perivascular genes separate PE from normal donors completely (AUC = 1.00)",
       x = NULL, y = "Donor Pseudobulk log2 CPM") +
  theme_pub(8.6) + theme(legend.position = "bottom")

save_fig(((p7a | p7b) + plot_layout(widths = c(1.0, 1.25))) / p7c + plot_layout(heights = c(1.65, 1.0)),
         "Fig7_TwoHit_VascularMural_Model", 14.5, 10.8)
cat("DONE polishing Fig 2, 3, 4, 7!\n")
