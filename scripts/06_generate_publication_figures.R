# 06_generate_publication_figures.R
# Purpose: Generate 6 publication-quality multi-panel figures (300 dpi PNG + vector PDF)
#          for the 15-cohort Endometriosis/Adenomyosis <-> Preeclampsia Multi-Omics Audit.
# Hardware discipline: Load Seurat objects sequentially for Fig 1 and immediately rm()+gc()
#          to stay well under 4.5 GB peak RAM on 8 GB M1 Mac.

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(ggrepel); library(RColorBrewer); library(scales)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
fig_dir <- file.path(proj, "results/figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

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
  cat(sprintf("Saved %s (.png & .pdf) [%.1f x %.1f in]\n", name, w, h))
}

# ==============================================================================
# FIG 1: Single-Cell Atlases QC & Donor-Level Compositional Profiles (propeller)
# ==============================================================================
cat("=== Generating Fig 1 ===\n")
seu14 <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))
emb14 <- as.data.frame(Embeddings(seu14, "umap"))
colnames(emb14) <- c("UMAP_1", "UMAP_2")
emb14$cell_type <- seu14$cell_type
emb14$disease   <- seu14$disease
rm(seu14); gc(verbose = FALSE)

# Subsample to 25,000 points for crisp, fast plotting without overplotting bloat (preserving rare clusters)
set.seed(20261211)
idx14 <- unlist(lapply(split(seq_len(nrow(emb14)), emb14$cell_type), function(v) {
  if (length(v) > 3000) sample(v, 3000) else v
}))
emb14_sub <- emb14[idx14, ]
cent14 <- emb14 %>% group_by(cell_type) %>% summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")

pal12 <- c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b",
           "#e377c2","#7f7f7f","#bcbd22","#17becf","#393b79","#e6550d")

p1a <- ggplot(emb14_sub, aes(UMAP_1, UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.65) +
  geom_label_repel(data = cent14, aes(label = cell_type), color = "black", fill = alpha("white", 0.8),
                   size = 2.6, fontface = "bold", box.padding = 0.25, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = pal12) +
  labs(title = "A. E-MTAB-14039 Secretory Endometrium snRNA-seq",
       subtitle = "52,721 clean nuclei (13 unique donors; 4 doublet clusters removed)",
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub(9.5) + theme(legend.position = "none")

prop14 <- read.csv(file.path(proj, "results/tables/E_MTAB_14039_14donors_propeller.csv"))
prop14 <- prop14 %>%
  mutate(log2FC = log2((PropMean.Endo + 1e-4) / (PropMean.Normal + 1e-4)),
         sig = ifelse(FDR < 0.05, "FDR < 0.05", ifelse(P.Value < 0.05, "P < 0.05 (FDR > 0.5)", "NS")),
         cluster = factor(BaselineProp.clusters, levels = rev(BaselineProp.clusters[order(log2FC)])))

p1b <- ggplot(prop14, aes(x = log2FC, y = cluster, fill = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.7, color = "grey20", linewidth = 0.25) +
  geom_text(aes(label = sprintf("FDR=%.2f", FDR), hjust = ifelse(log2FC >= 0, -0.1, 1.1)), size = 2.6) +
  scale_fill_manual(values = c("FDR < 0.05" = "#d62728", "P < 0.05 (FDR > 0.5)" = "#ff9896", "NS" = "grey75"), name = "propeller") +
  scale_x_continuous(limits = c(-1.5, 2.2)) +
  labs(title = "B. Endometriosis vs Normal Composition (propeller)",
       subtitle = "No cell type reaches FDR < 0.05 across all 6 Normal vs 8 Endo libraries",
       x = "log2(Endo / Normal Mean Proportion)", y = NULL) +
  theme_pub(9.5) + theme(legend.position = "bottom")

# Yang 2023 PE Decidua UMAP & propeller
seu_pe <- readRDS(file.path(proj, "data/processed/Yang2023_PE_decidua_annotated.rds"))
seu_pe <- subset(seu_pe, subset = orig.ident != "deci1" & !(cell_type %in% c("RBC", "EVT_Fetal")))
emb_pe <- as.data.frame(Embeddings(seu_pe, "umap"))
colnames(emb_pe) <- c("UMAP_1", "UMAP_2")
emb_pe$cell_type <- seu_pe$cell_type
rm(seu_pe); gc(verbose = FALSE)

cent_pe <- emb_pe %>% group_by(cell_type) %>% summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
p1c <- ggplot(emb_pe, aes(UMAP_1, UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.65) +
  geom_label_repel(data = cent_pe, aes(label = cell_type), color = "black", fill = alpha("white", 0.8),
                   size = 2.6, fontface = "bold", box.padding = 0.25, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = pal12) +
  labs(title = "C. Yang 2023 PE Maternal Decidua scRNA-seq",
       subtitle = "16,068 maternal cells (N=4 Normal vs 3 PE; excl. deci1_NM, RBC, EVT)",
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub(9.5) + theme(legend.position = "none")

prop_pe <- read.csv(file.path(proj, "results/tables/Yang2023_propeller_maternal_clean7.csv"))
prop_pe <- prop_pe %>%
  mutate(log2FC = log2((PropMean.PE + 1e-4) / (PropMean.Normal + 1e-4)),
         sig = ifelse(FDR < 0.05, "FDR < 0.05", ifelse(P.Value < 0.05, "P < 0.05 (FDR < 0.10)", "NS")),
         cluster = factor(BaselineProp.clusters, levels = rev(BaselineProp.clusters[order(log2FC)])))

p1d <- ggplot(prop_pe, aes(x = log2FC, y = cluster, fill = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.7, color = "grey20", linewidth = 0.25) +
  geom_text(aes(label = sprintf("FDR=%.2f", FDR), hjust = ifelse(log2FC >= 0, -0.1, 1.1)), size = 2.6) +
  scale_fill_manual(values = c("FDR < 0.05" = "#d62728", "P < 0.05 (FDR < 0.10)" = "#fdae6b", "NS" = "grey75"), name = "propeller") +
  scale_x_continuous(limits = c(-5.6, 2.5)) +
  labs(title = "D. PE vs Normal Decidua Composition (Positive Control)",
       subtitle = "dFB_MyoFB expanded 2.6x (P=0.041); dT/Plasma_B/Mast depleted (FDR<0.05)",
       x = "log2(PE / Normal Mean Proportion)", y = NULL) +
  theme_pub(9.5) + theme(legend.position = "bottom")

fig1 <- (p1a | p1b) / (p1c | p1d)
save_fig(fig1, "Fig1_SingleCell_Atlases_QC", 12.5, 10.0)

# ==============================================================================
# FIG 2: Forensic Anatomy of Major Public-Data Confounders (4 Quantitative Proofs)
# ==============================================================================
cat("=== Generating Fig 2 ===\n")
pd <- readRDS(file.path(proj, "data/processed/Master_13Cohort_PlotData.rds"))

# 2A: GSE172381 Menstrual Cycle-Clock Imbalance
df172 <- pd$df172_qc
p172_val <- t.test(sec_clock ~ group, df172)$p.value
p2a <- ggplot(df172, aes(x = subcohort, y = sec_clock, fill = subcohort)) +
  geom_boxplot(alpha = 0.65, outlier.shape = NA, width = 0.55) +
  geom_jitter(width = 0.16, size = 2.0, alpha = 0.85) +
  scale_fill_manual(values = c("Control (PE_Cb)" = "#4575b4", "Control (EP-C)" = "#91bfdb", "Prior sPE" = "#d73027")) +
  labs(title = "A. Trap C2: GSE172381 Cycle-Clock Imbalance (N=40)",
       subtitle = sprintf("Non-pregnant sPE endometrium: Ctrl=-0.98 vs sPE=+0.65 (t-test P=%.2e)", p172_val),
       x = NULL, y = "Molecular Secretory Clock Z-score") +
  theme_pub(9.5) + theme(legend.position = "none")

# 2B: GSE60438 Blood PC1 Contamination + 7-Week GA Gap
df60 <- pd$df60_qc
p2b <- ggplot(df60, aes(x = PC1, y = blood_z, color = ga, shape = group)) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE, color = "grey30", linetype = "dashed", linewidth = 0.6) +
  scale_color_viridis_c(option = "plasma", name = "GA (wks)") +
  scale_shape_manual(values = c("Control" = 16, "PE" = 17), name = "Group") +
  labs(title = "B. Trap C3: GSE60438 Blood Contamination & GA Gap (N=77)",
       subtitle = sprintf("PC1 (%.1f%% var) tracks HBM/CXCR2 blood (r=%.2f); GA 39.2w vs 32.5w (P=2.3e-10)",
                          pd$pc1_var60, cor(df60$PC1, df60$blood_z)),
       x = sprintf("Expression PC1 (%.1f%% variance)", pd$pc1_var60), y = "Peripheral Blood / Neutrophil Z-score") +
  theme_pub(9.5)

# 2C: E-MTAB-14039 Heat-Shock Stress Confounding (13 Unique Individuals)
um13 <- pd$um13
p_hsp <- t.test(hsp_all ~ disease, um13)$p.value
p2c <- ggplot(um13, aes(x = sec_clock, y = hsp_all, color = disease, shape = cycle_stage_fine)) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
  geom_point(size = 3.2, alpha = 0.9) +
  geom_text_repel(aes(label = true_indiv), size = 2.6, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Normal" = "#2b83ba", "Endo" = "#d7191c"), name = "Disease") +
  scale_shape_manual(values = c("Secretory Early" = 15, "Secretory" = 16, "Secretory Mid" = 17), name = "Sub-phase") +
  labs(title = "C. Trap C6: E-MTAB-14039 Heat-Shock Stress Confounder",
       subtitle = sprintf("13 deduplicated donors: 7-gene HSP score higher in Endo (P=%.4f; independent of clock r=0.09)", p_hsp),
       x = "Whole-Biopsy Secretory Molecular Clock Z", y = "7-Gene Heat-Shock Stress Z-score") +
  theme_pub(9.5)

# 2D: GSE244236 Adenomyosis Organoids Dead Library + Undifferentiated B7-B11 Batch
df244 <- pd$df244_qc
p2d <- ggplot(df244, aes(x = PAEP, y = MKI67, color = qc_status, shape = group)) +
  geom_vline(xintercept = 6, linetype = "dashed", color = "grey40") +
  geom_point(size = 3.0, alpha = 0.9) +
  geom_text_repel(data = df244 %>% filter(qc_status != "Clean Differentiated (PAEP>6)"),
                  aes(label = code), size = 2.5, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("Failed Library (539 reads)" = "#000000",
                                "Undifferentiated Ctrl Batch (B7-B11)" = "#e66101",
                                "Clean Differentiated (PAEP>6)" = "#1b9e77"), name = "QC Class") +
  scale_shape_manual(values = c("Ctrl" = 16, "Adeno" = 17), name = "Group") +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.14))) +
  labs(title = "D. Trap C8: GSE244236 Organoid Dead Library & Ctrl Batch",
       subtitle = "Excl. ADENO2 (539 reads) & undifferentiated B7-B11 (PAEP<6) drops DEGs: 676 -> 0",
       x = "PAEP (Differentiation Marker, log2 CPM)", y = "MKI67 (Proliferation Marker, log2 CPM)") +
  theme_pub(9.5) + theme(legend.position = "bottom", legend.box = "vertical")

fig2 <- (p2a | p2b) / (p2c | p2d)
save_fig(fig2, "Fig2_Eight_Confounders_Forensics", 13.0, 10.5)

# ==============================================================================
# FIG 3: Before-vs-After Confounder Attenuation vs Gold-Standard Positive Control
# ==============================================================================
cat("=== Generating Fig 3 ===\n")
mm <- pd$mat_master
att_df <- data.frame(
  Case = factor(c(
    "Positive Control:\nGSE203507 EOPE (RNA-seq) <-> GSE75010 EOPE (Array)",
    "Trap C5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 UtPI -> GSE203507 RNA-seq",
    "Trap C5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 EOPE -> GSE203507 RNA-seq",
    "Trap C8 (Dead Lib + B7-B11 Batch):\nGSE244236 Gest Organoids vs GSE75010 EOPE (Raw -> PAEP>6)",
    "Trap C6 (HSP Stress + Dup Donor):\nE-MTAB-14039 eMac vs GSE203507 EOPE (Raw -> Clk+HSP Adj)",
    "Trap C4 (Healthy Control Batch):\nGSE51981 ModSev vs Healthy (Array) -> ModSev vs Mild (RNA-seq)"
  ), levels = rev(c(
    "Positive Control:\nGSE203507 EOPE (RNA-seq) <-> GSE75010 EOPE (Array)",
    "Trap C5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 UtPI -> GSE203507 RNA-seq",
    "Trap C5 (Same-Platform GPL6244):\nGSE78851 Adeno vs GSE75010 EOPE -> GSE203507 RNA-seq",
    "Trap C8 (Dead Lib + B7-B11 Batch):\nGSE244236 Gest Organoids vs GSE75010 EOPE (Raw -> PAEP>6)",
    "Trap C6 (HSP Stress + Dup Donor):\nE-MTAB-14039 eMac vs GSE203507 EOPE (Raw -> Clk+HSP Adj)",
    "Trap C4 (Healthy Control Batch):\nGSE51981 ModSev vs Healthy (Array) -> ModSev vs Mild (RNA-seq)"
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
  geom_point(data = att_df %>% filter(!is_pos), aes(x = Before, color = "Before QC (Confounded Trap)"), size = 4.2) +
  geom_point(data = att_df %>% filter(!is_pos), aes(x = After,  color = "After QC (Corrected / Cross-Platform)"), size = 4.2) +
  geom_point(data = att_df %>% filter(is_pos),  aes(x = Before, color = "Intra-PE Positive Control"), size = 5.0, shape = 18) +
  geom_text(data = att_df %>% filter(!is_pos), aes(x = Before, label = sprintf("%+.3f", Before)),
            nudge_y = 0.28, size = 3.0, fontface = "bold", color = "#b2182b") +
  geom_text(data = att_df %>% filter(!is_pos), aes(x = After, label = sprintf("%+.3f", After)),
            nudge_y = -0.30, size = 3.0, fontface = "bold", color = "#2166ac") +
  geom_text(data = att_df %>% filter(is_pos), aes(x = Before, label = sprintf("Positive Control: %+.3f (empP=0.025)", Before)),
            hjust = 1.08, size = 3.2, fontface = "bold", color = "#1b7837") +
  scale_color_manual(values = c(
    "Before QC (Confounded Trap)" = "#d6604d",
    "After QC (Corrected / Cross-Platform)" = "#2166ac",
    "Intra-PE Positive Control" = "#1b7837"
  ), name = NULL) +
  scale_x_continuous(limits = c(-0.15, 0.52), breaks = seq(-0.1, 0.5, 0.1)) +
  labs(title = "Confounder Attenuation Audit: Apparent Cross-Disease Signals Collapse After QC",
       subtitle = "Shaded grey band indicates |rho| < 0.10 null zone; positive control proves high cross-platform power (+0.398)",
       x = "Whole-Transcriptome Spearman Rank Correlation (rho)", y = NULL) +
  theme_pub(10) + theme(legend.position = "bottom", legend.justification = "center", axis.text.y = element_text(size = 8.8))

save_fig(p3, "Fig3_Before_After_Confounder_Attenuation", 11.2, 6.2)

# ==============================================================================
# FIG 4: Master 17x9 Concordance Heatmap + 200x Empirical Permutation Nulls
# ==============================================================================
cat("=== Generating Fig 4 ===\n")
hm_df <- as.data.frame(mm) %>%
  mutate(Row = rownames(mm)) %>%
  pivot_longer(-Row, names_to = "Col", values_to = "rho")

hm_df$Row <- factor(hm_df$Row, levels = rev(rownames(mm)))
hm_df$Col <- factor(hm_df$Col, levels = colnames(mm))
hm_df$Group <- ifelse(grepl("^PosCtrl", hm_df$Row), "1. Positive Controls",
               ifelse(grepl("^Trap", hm_df$Row), "2. Confounded Traps (Pre-QC)",
               ifelse(grepl("^Clean Endo", hm_df$Row), "3. Clean Endometriosis", "4. Clean Adenomyosis")))

p4a <- ggplot(hm_df, aes(x = Col, y = Row, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(is.na(rho), "—", sprintf("%+.2f", rho)),
                color = ifelse(!is.na(rho) & abs(rho) > 0.25, "white", "black")),
            size = 2.7, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
                       limits = c(-0.45, 0.68), na.value = "grey90", name = "Spearman\nrho") +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "A. Master Cross-Cohort Concordance Matrix (15 Human Multi-Omics Cohorts)",
       subtitle = "Strong intra-PE replication (+0.26 to +0.68) vs near-zero clean Endo/Adeno concordance (|rho| < 0.15)",
       x = NULL, y = NULL) +
  theme_pub(8.8) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.2),
        axis.text.y = element_text(size = 8.0),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 8.0))

# Panel 4B: 200x Donor-Label Empirical Permutation Nulls
perm_map <- c(
  PosCtrl_EOPE203_vs_EOPE75     = "PosCtrl: EOPE203 vs EOPE75",
  E14_eMac_Unadj_vs_EOPE203     = "Trap: E14 eMac (Unadj HSP)",
  E14_eMac_ClkHSP_vs_EOPE203    = "Clean: E14 eMac (Clk+HSP Adj)",
  GSE185392_Adeno_vs_EOPE203    = "Clean: GSE185392 Adeno",
  GSE190580_Myo_vs_EOPE203      = "Clean: GSE190580 Myometrium",
  GSE244236_GestClean_vs_EOPE75 = "Clean: GSE244236 Org (PAEP>6)"
)
perm_df <- bind_rows(lapply(names(perm_map), function(k) {
  data.frame(
    Contrast = factor(perm_map[[k]], levels = unname(perm_map)),
    null_rho = pd$perm_res[[k]]$null,
    obs_rho  = pd$perm_res[[k]]$obs,
    emp_p    = pd$perm_res[[k]]$emp_p,
    type     = ifelse(grepl("PosCtrl", k), "Positive Control",
               ifelse(grepl("Unadj", k), "Confounded Trap", "Clean Post-QC"))
  )
}))
perm_ann <- perm_df %>% distinct(Contrast, obs_rho, emp_p, type)

p4b <- ggplot(perm_df, aes(x = null_rho)) +
  geom_histogram(bins = 24, fill = "grey78", color = "white", linewidth = 0.2) +
  geom_vline(data = perm_ann, aes(xintercept = obs_rho, color = type), linewidth = 1.1, linetype = "solid") +
  geom_label(data = perm_ann, aes(x = -Inf, y = Inf, label = sprintf("obs = %+.3f\nempP = %.3f", obs_rho, emp_p), color = type),
             hjust = -0.05, vjust = 1.15, size = 2.7, fontface = "bold", fill = alpha("white", 0.85), show.legend = FALSE) +
  scale_color_manual(values = c("Positive Control" = "#1b7837", "Confounded Trap" = "#d73027", "Clean Post-QC" = "#2166ac"), name = NULL) +
  facet_wrap(~ Contrast, ncol = 2, scales = "free_y") +
  scale_x_continuous(limits = c(-0.45, 0.50)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.28))) +
  labs(title = "B. 200x Donor-Label Empirical Permutation Tests",
       subtitle = "Only Positive Control and unadjusted HSP trap exceed donor-permutation null",
       x = "Permuted Spearman rho", y = "Permutations (n=200)") +
  theme_pub(8.8) + theme(legend.position = "bottom")

fig4 <- p4a + p4b + plot_layout(widths = c(1.35, 1.0))
save_fig(fig4, "Fig4_Master_15Cohort_Concordance_Permutations", 15.0, 8.2)

# ==============================================================================
# FIG 5: 6 Canonical Mechanism Modules (FGSEA) Across Clean Endo/Adeno vs PE
# ==============================================================================
cat("=== Generating Fig 5 ===\n")
fg <- pd$fg_df
fg$cohort <- factor(fg$cohort, levels = c(
  "E14 eMac (Adj)","E14 dSC (Adj)","G130435 Mac","G51981 Sev","G6364 Sec",
  "G185392 Adeno","G190580 Myo","G244236 Gest",
  "G203507 EOPE","G75010 EOPE","G94643 sPEbas","Yang dSC","Yang dMac","Yang Endoth"
))
fg$Domain <- ifelse(fg$cohort %in% c("E14 eMac (Adj)","E14 dSC (Adj)","G130435 Mac","G51981 Sev","G6364 Sec"), "Clean Endometriosis",
             ifelse(fg$cohort %in% c("G185392 Adeno","G190580 Myo","G244236 Gest"), "Clean Adenomyosis", "Preeclampsia (EOPE / Decidua)"))
fg$Domain <- factor(fg$Domain, levels = c("Clean Endometriosis", "Clean Adenomyosis", "Preeclampsia (EOPE / Decidua)"))
fg$neglogp <- pmin(-log10(pmax(fg$pval, 1e-6)), 5)
fg$sig_lbl <- ifelse(fg$pval < 0.01, "**", ifelse(fg$pval < 0.05, "*", ""))

p5 <- ggplot(fg, aes(x = cohort, y = pathway, fill = NES, size = neglogp)) +
  geom_point(shape = 21, color = "grey20", stroke = 0.4) +
  geom_text(aes(label = sig_lbl), size = 3.5, vjust = 0.75, color = "black", fontface = "bold") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-2.6, 2.6), name = "FGSEA NES") +
  scale_size_continuous(range = c(2.5, 9.5), name = "-log10(P)") +
  facet_grid(. ~ Domain, scales = "free_x", space = "free_x") +
  labs(title = "Canonical Reproductive & Vascular Mechanism Modules Across 14 Confounder-Adjusted Contrasts",
       subtitle = "Strong placental hypoxia (+2.4) & decidual remodeling in PE, but zero consistent direction across clean Endometriosis/Adenomyosis (* P<0.05, ** P<0.01)",
       x = NULL, y = NULL) +
  theme_pub(9.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8.5),
        axis.text.y = element_text(face = "bold", size = 9.5))

save_fig(p5, "Fig5_Mechanism_Modules_FGSEA", 12.2, 5.2)

# ==============================================================================
# FIG 6: Positive-Control Proof of Pipeline Power & Validated PE Decidua Biology
# ==============================================================================
cat("=== Generating Fig 6 ===\n")
# 6A: GSE203507 (RNA-seq) vs GSE75010 (Array) EOPE Scatter
cm_pos <- intersect(rownames(pd$r203_eo), rownames(pd$r75_eo))
sc_df <- data.frame(
  gene = cm_pos,
  lfc203 = pd$r203_eo[cm_pos, "logFC"],
  lfc75  = pd$r75_eo[cm_pos, "logFC"]
)
pos_genes <- c("FLT1","LEP","ENG","FSTL3","INHBA","HTRA4","PAPPA2","NDRG1","HILPDA","TREM1","SIGLEC6")
p6a <- ggplot(sc_df, aes(x = lfc203, y = lfc75)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_point(color = "grey65", size = 0.5, alpha = 0.45) +
  geom_point(data = sc_df %>% filter(gene %in% pos_genes), color = "#d73027", size = 2.4) +
  geom_text_repel(data = sc_df %>% filter(gene %in% pos_genes), aes(label = gene),
                  color = "#b2182b", size = 2.9, fontface = "bold", max.overlaps = 20) +
  labs(title = "A. Positive Control: Cross-Platform EOPE Replication",
       subtitle = sprintf("GSE203507 (RNA-seq) vs GSE75010 (<34w Array): rho = %+.3f (empP=0.025)",
                          cor(sc_df$lfc203, sc_df$lfc75, method = "spearman")),
       x = "GSE203507 EOPE vs iPTB (log2FC, GA+Sex Adj)", y = "GSE75010 EOPE <34w (log2FC, GA Adj)") +
  theme_pub(9.5)

# 6B: Yang 2023 Endothelial Volcano
de_en <- pd$pb_pe$Endothelial
de_en$gene <- rownames(de_en)
de_en$sig <- ifelse(de_en$FDR < 0.05, "FDR < 0.05", ifelse(de_en$FDR < 0.10, "FDR < 0.10", "NS"))
lbl_en <- c("NOSTRIN","ENPP2","FABP5","SPARCL1","KISS1","CDKN2A","ACKR1","KCNK3")
p6b <- ggplot(de_en, aes(x = logFC, y = -log10(PValue), color = sig)) +
  geom_point(size = 1.0, alpha = 0.65) +
  geom_text_repel(data = de_en %>% filter(gene %in% lbl_en | FDR < 0.06), aes(label = gene),
                  size = 2.8, fontface = "bold", max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#d73027", "FDR < 0.10" = "#f46d43", "NS" = "grey75"), name = NULL) +
  labs(title = "B. Yang 2023 PE Decidua Endothelial Pseudobulk DE",
       subtitle = "Donor-level edgeR QL F-test (N=4v3 clean); strong vascular remodeling",
       x = "log2FC (PE vs Normal)", y = "-log10(P-value)") +
  theme_pub(9.5) + theme(legend.position = "bottom")

# 6C: Yang 2023 Perivascular Volcano
de_pv <- pd$pb_pe$Perivascular
de_pv$gene <- rownames(de_pv)
de_pv$sig <- ifelse(de_pv$FDR < 0.05, "FDR < 0.05", ifelse(de_pv$FDR < 0.10, "FDR < 0.10", "NS"))
lbl_pv <- c("SLN","CXCL14","COL1A1","COL3A1","LOXL2")
p6c <- ggplot(de_pv, aes(x = logFC, y = -log10(PValue), color = sig)) +
  geom_point(size = 1.0, alpha = 0.65) +
  geom_text_repel(data = de_pv %>% filter(gene %in% lbl_pv | FDR < 0.05), aes(label = gene),
                  size = 2.8, fontface = "bold", box.padding = 0.35, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#d73027", "FDR < 0.10" = "#f46d43", "NS" = "grey75"), name = NULL) +
  labs(title = "C. Yang 2023 PE Decidua Perivascular Pseudobulk DE",
       subtitle = "SLN (-5.29, FDR=0.005) & CXCL14 (+3.08, FDR=0.028) highlight mural dysfunction",
       x = "log2FC (PE vs Normal)", y = "-log10(P-value)") +
  theme_pub(9.5) + theme(legend.position = "bottom")

# 6D: Yang 2023 Top GO-BP Pathways across Maternal Lineages
go_y <- read.csv(file.path(proj, "results/tables/Yang2023_maternal_lineages_gseGO_BP.csv"))
top_go <- go_y %>%
  filter(lineage %in% c("Endothelial", "Perivascular", "dFB_MyoFB", "dSC"), p.adjust < 0.03) %>%
  group_by(lineage) %>%
  slice_min(order_by = p.adjust, n = 4, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(term = paste0(lineage, ": ", substr(Description, 1, 42)),
         term = factor(term, levels = rev(unique(term[order(NES)]))))

p6d <- ggplot(top_go, aes(x = NES, y = term, fill = NES > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.72, color = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "#4575b4"),
                    labels = c("TRUE" = "Up in PE", "FALSE" = "Down in PE"), name = NULL) +
  labs(title = "D. Validated PE Maternal Decidua GO-BP Pathways",
       subtitle = "Endothelial angiogenesis UP; Perivascular/dFB collagen & ECM DOWN (padj<0.03)",
       x = "Normalized Enrichment Score (NES)", y = NULL) +
  theme_pub(8.8) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.8))

fig6 <- (p6a | p6b) / (p6c | p6d)
save_fig(fig6, "Fig6_PE_Positive_Controls_and_Decidua_Targets", 13.0, 10.2)

cat("\nALL 6 PUBLICATION FIGURES GENERATED SUCCESSFULLY!\n")
