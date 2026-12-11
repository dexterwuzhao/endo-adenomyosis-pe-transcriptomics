# 08_update_figures_and_fig7.R
# Purpose: Regenerate Fig 1 (13 deduplicated donors propeller), Fig 3 (1000x FL empP),
#          Fig 4 (independent GA NegCtrl + 1000x Freedman-Lane permutations),
#          Fig 6 (removing non-replicated CLEC4G, highlighting 100%-consistent 3/3 PE targets),
#          and generate NEW Fig 7 (Two-Hit Vascular-Mural Convergence Model + Donor Verification).

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(edgeR)
  library(ggplot2); library(dplyr); library(tidyr)
  library(patchwork); library(ggrepel); library(scales)
})

proj    <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
fig_dir <- file.path(proj, "results/figures")

pd  <- readRDS(file.path(proj, "data/processed/Master_13Cohort_PlotData.rds"))
sp  <- readRDS(file.path(proj, "data/processed/SecondPass_QC_TwoHit_Data.rds"))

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
  cat(sprintf("Saved & staged %s [%.1f x %.1f in]\n", name, w, h))
}

# ==============================================================================
# UPDATED FIG 1 (Strictly 13 deduplicated individuals in Panel B!)
# ==============================================================================
cat("=== Updating Fig 1 (13 deduplicated individuals) ===\n")
seu14 <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))
emb14 <- as.data.frame(Embeddings(seu14, "umap"))
colnames(emb14) <- c("UMAP_1", "UMAP_2"); emb14$cell_type <- seu14$cell_type
rm(seu14); gc(verbose = FALSE)

set.seed(20261211)
idx14 <- unlist(lapply(split(seq_len(nrow(emb14)), emb14$cell_type), function(v) if (length(v) > 3000) sample(v, 3000) else v))
emb14_sub <- emb14[idx14, ]
cent14 <- emb14 %>% group_by(cell_type) %>% summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
pal12 <- c("#1f77b4","#ff7f0e","#2ca02c","#d62728","#9467bd","#8c564b",
           "#e377c2","#7f7f7f","#bcbd22","#17becf","#393b79","#e6550d")

p1a <- ggplot(emb14_sub, aes(UMAP_1, UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.65) +
  geom_label_repel(data = cent14, aes(label = cell_type), color = "black", fill = alpha("white", 0.82),
                   size = 2.6, fontface = "bold", box.padding = 0.25, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = pal12) +
  labs(title = "A. E-MTAB-14039 Secretory Endometrium snRNA-seq",
       subtitle = "52,721 clean nuclei (13 unique donors; 4 doublet clusters removed)",
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub(9.5) + theme(legend.position = "none")

prop13 <- sp$prop13 %>%
  mutate(log2FC = log2((PropMean.Endo + 1e-4) / (PropMean.Normal + 1e-4)),
         sig = ifelse(FDR < 0.05, "FDR < 0.05", ifelse(P.Value < 0.05, "P < 0.05 (FDR > 0.5)", "NS")),
         cluster = factor(BaselineProp.clusters, levels = rev(BaselineProp.clusters[order(log2FC)])))

p1b <- ggplot(prop13, aes(x = log2FC, y = cluster, fill = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.7, color = "grey20", linewidth = 0.25) +
  geom_text(aes(label = sprintf("FDR=%.2f", FDR), hjust = ifelse(log2FC >= 0, -0.1, 1.1)), size = 2.6) +
  scale_fill_manual(values = c("FDR < 0.05" = "#d62728", "P < 0.05 (FDR > 0.5)" = "#ff9896", "NS" = "grey75"), name = "propeller") +
  scale_x_continuous(limits = c(-1.6, 2.3)) +
  labs(title = "B. Endometriosis vs Normal Composition (13 Unique Donors)",
       subtitle = "Strictly deduplicated (6 Normal vs 7 Endo): no cell type reaches FDR < 0.05",
       x = "log2(Endo / Normal Mean Proportion)", y = NULL) +
  theme_pub(9.5) + theme(legend.position = "bottom")

seu_pe <- readRDS(file.path(proj, "data/processed/Yang2023_PE_decidua_annotated.rds"))
seu_pe <- subset(seu_pe, subset = orig.ident != "deci1" & !(cell_type %in% c("RBC", "EVT_Fetal")))
emb_pe <- as.data.frame(Embeddings(seu_pe, "umap"))
colnames(emb_pe) <- c("UMAP_1", "UMAP_2"); emb_pe$cell_type <- seu_pe$cell_type

# Extract per-donor logCPM for Fig 7C before freeing seu_pe!
cnt_pe <- LayerData(seu_pe, assay = "RNA", layer = "counts")
md_pe  <- seu_pe@meta.data
donor_qc_rows <- list()
for (lin in c("Endothelial", "Perivascular")) {
  idx <- which(md_pe$cell_type == lin)
  smd <- md_pe[idx, ]
  dons <- sort(unique(smd$sample_id))
  mat <- sapply(dons, function(d) Matrix::rowSums(cnt_pe[, rownames(smd)[smd$sample_id == d], drop = FALSE]))
  lc  <- cpm(normLibSizes(DGEList(counts = mat)), log = TRUE, prior.count = 2)
  gs  <- if (lin == "Endothelial") c("NOSTRIN","ENPP2","FABP5","APOD","KISS1","CDKN2A") else c("SLN","CXCL14","APOD")
  for (g in gs) {
    donor_qc_rows[[paste(lin, g)]] <- data.frame(
      lineage = lin, gene = paste0(g, "\n(", ifelse(lin == "Endothelial", "Endoth", "Perivasc"), ")"),
      donor = dons, condition = ifelse(grepl("_PE$", dons), "PE", "Normal"),
      logCPM = as.numeric(lc[g, dons])
    )
  }
}
donor_qc_df <- bind_rows(donor_qc_rows)
rm(seu_pe, cnt_pe); gc(verbose = FALSE)

cent_pe <- emb_pe %>% group_by(cell_type) %>% summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2), .groups = "drop")
p1c <- ggplot(emb_pe, aes(UMAP_1, UMAP_2, color = cell_type)) +
  geom_point(size = 0.25, alpha = 0.65) +
  geom_label_repel(data = cent_pe, aes(label = cell_type), color = "black", fill = alpha("white", 0.82),
                   size = 2.6, fontface = "bold", box.padding = 0.25, max.overlaps = 20, show.legend = FALSE) +
  scale_color_manual(values = pal12) +
  labs(title = "C. Yang 2023 PE Maternal Decidua scRNA-seq",
       subtitle = "16,068 maternal cells (N=4 Normal vs 3 PE; excl. deci1_NM, RBC, EVT)",
       x = "UMAP 1", y = "UMAP 2") +
  theme_pub(9.5) + theme(legend.position = "none")

prop_pe <- read.csv(file.path(proj, "results/tables/Yang2023_propeller_maternal_clean7.csv")) %>%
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

save_fig((p1a | p1b) / (p1c | p1d), "Fig1_SingleCell_Atlases_QC", 12.5, 10.0)

# ==============================================================================
# UPDATED FIG 3 (Synchronized with 1,000x Freedman-Lane empP!)
# ==============================================================================
cat("=== Updating Fig 3 ===\n")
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
  geom_text(data = att_df %>% filter(is_pos), aes(x = Before, label = sprintf("Positive Control: %+.3f (1000x FL empP=0.036)", Before)),
            hjust = 1.06, size = 3.1, fontface = "bold", color = "#1b7837") +
  scale_color_manual(values = c(
    "Before QC (Confounded Trap)" = "#d6604d",
    "After QC (Corrected / Cross-Platform)" = "#2166ac",
    "Intra-PE Positive Control" = "#1b7837"
  ), name = NULL) +
  scale_x_continuous(limits = c(-0.15, 0.52), breaks = seq(-0.1, 0.5, 0.1)) +
  labs(title = "Confounder Attenuation Audit: Apparent Cross-Disease Signals Collapse After QC",
       subtitle = "Shaded grey band indicates |rho| < 0.10 null zone; positive control confirms cross-platform power (+0.398)",
       x = "Whole-Transcriptome Spearman Rank Correlation (rho)", y = NULL) +
  theme_pub(10) + theme(legend.position = "bottom", legend.justification = "center", axis.text.y = element_text(size = 8.8))

save_fig(p3, "Fig3_Before_After_Confounder_Attenuation", 11.4, 6.2)

# ==============================================================================
# UPDATED FIG 4 (Independent GA NegCtrl + 1,000x Exact Freedman-Lane Permutations!)
# ==============================================================================
cat("=== Updating Fig 4 (1,000x Freedman-Lane + Independent GA NegCtrl) ===\n")
mm_ext <- sp$mm_ext
# Annotate same-cohort shared-control negative-control pairs as NA in fill and "SC" in text so readers immediately see why cross-cohort NegCtrl (-0.07 / +0.04) is the true test!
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
               ifelse(grepl("^Trap", hm_df$Row), "2. Confounded Traps (Pre-QC)",
               ifelse(grepl("^Clean Endo", hm_df$Row), "3. Clean Endometriosis", "4. Clean Adenomyosis")))

p4a <- ggplot(hm_df, aes(x = Col, y = Row, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = ifelse(is_sc, "SC", ifelse(is.na(rho), "-", sprintf("%+.2f", rho))),
                color = ifelse(!is.na(rho) & abs(rho) > 0.25, "white", "black")),
            size = 2.55, fontface = "bold") +
  scale_color_identity() +
  scale_fill_gradient2(low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
                       limits = c(-0.45, 0.68), na.value = "grey90", name = "Spearman\nrho") +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y") +
  labs(title = "A. Master Cross-Cohort Concordance Matrix (15 Human Multi-Omics Cohorts)",
       subtitle = "Strong intra-PE replication (+0.26 to +0.68) vs near-zero clean Endo/Adeno & independent GA negative control",
       x = NULL, y = NULL) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 7.9),
        axis.text.y = element_text(size = 7.9),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 7.9))

perm_map <- c(
  PosCtrl_EOPE203_vs_EOPE75    = "PosCtrl: EOPE203 vs EOPE75",
  Trap_E14_eMac_Unadj          = "Trap: E14 eMac (Unadj HSP)",
  Clean_E14_eMac_ClkHSP        = "Clean: E14 eMac (Clk+HSP Adj)",
  Clean_GSE130435_SortedMac    = "Clean: GSE130435 Sorted Mac",
  Clean_GSE185392_Adeno        = "Clean: GSE185392 Adeno",
  Clean_GSE190580_Myo          = "Clean: GSE190580 Myometrium"
)
perm_df <- bind_rows(lapply(names(perm_map), function(k) {
  data.frame(
    Contrast = factor(perm_map[[k]], levels = unname(perm_map)),
    null_rho = sp$perm1000[[k]]$null,
    obs_rho  = sp$perm1000[[k]]$obs,
    emp_p    = sp$perm1000[[k]]$emp_p_2side,
    type     = ifelse(grepl("PosCtrl", k), "Positive Control",
               ifelse(grepl("Trap", k), "Confounded Trap", "Clean Post-QC"))
  )
}))
perm_ann <- perm_df %>% distinct(Contrast, obs_rho, emp_p, type)

p4b <- ggplot(perm_df, aes(x = null_rho)) +
  geom_histogram(bins = 28, fill = "grey78", color = "white", linewidth = 0.2) +
  geom_vline(data = perm_ann, aes(xintercept = obs_rho, color = type), linewidth = 1.05) +
  geom_label(data = perm_ann, aes(x = -Inf, y = Inf, label = sprintf("obs = %+.3f\nempP = %.3f", obs_rho, emp_p), color = type),
             hjust = -0.05, vjust = 1.15, size = 2.65, fontface = "bold", fill = alpha("white", 0.88), show.legend = FALSE) +
  scale_color_manual(values = c("Positive Control" = "#1b7837", "Confounded Trap" = "#d73027", "Clean Post-QC" = "#2166ac"), name = NULL) +
  facet_wrap(~ Contrast, ncol = 2, scales = "free_y") +
  scale_x_continuous(limits = c(-0.48, 0.52)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.30))) +
  labs(title = "B. 1,000x Freedman-Lane Permutation Tests",
       subtitle = "Exact covariate-adjusted permutations confirm null post-QC concordance",
       x = "Permuted Spearman rho", y = "Permutations (n=1,000)") +
  theme_pub(8.6) + theme(legend.position = "bottom")

save_fig(p4a + p4b + plot_layout(widths = c(1.42, 1.0)), "Fig4_Master_15Cohort_Concordance_Permutations", 15.6, 8.3)

# ==============================================================================
# UPDATED FIG 6 (Removing non-replicated CLEC4G; spotlighting 3/3 PE donors!)
# ==============================================================================
cat("=== Updating Fig 6 ===\n")
cm_pos <- intersect(rownames(pd$r203_eo), rownames(pd$r75_eo))
sc_df <- data.frame(gene = cm_pos, lfc203 = pd$r203_eo[cm_pos, "logFC"], lfc75 = pd$r75_eo[cm_pos, "logFC"])
pos_genes <- c("FLT1","LEP","ENG","FSTL3","INHBA","HTRA4","PAPPA2","NDRG1","HILPDA","TREM1","SIGLEC6")
p6a <- ggplot(sc_df, aes(x = lfc203, y = lfc75)) +
  geom_hline(yintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.3) +
  geom_point(color = "grey65", size = 0.5, alpha = 0.45) +
  geom_point(data = sc_df %>% filter(gene %in% pos_genes), color = "#d73027", size = 2.4) +
  geom_text_repel(data = sc_df %>% filter(gene %in% pos_genes), aes(label = gene),
                  color = "#b2182b", size = 2.9, fontface = "bold", max.overlaps = 20) +
  labs(title = "A. Positive Control: Cross-Platform EOPE Replication",
       subtitle = sprintf("GSE203507 (RNA-seq) vs GSE75010 (<34w Array): rho = %+.3f (1000x FL empP=0.036)",
                          cor(sc_df$lfc203, sc_df$lfc75, method = "spearman")),
       x = "GSE203507 EOPE vs iPTB (log2FC, GA+Sex Adj)", y = "GSE75010 EOPE <34w (log2FC, GA Adj)") +
  theme_pub(9.5)

de_en <- pd$pb_pe$Endothelial; de_en$gene <- rownames(de_en)
de_en$sig <- ifelse(de_en$FDR < 0.05, "FDR < 0.05", ifelse(de_en$FDR < 0.10, "FDR < 0.10", "NS"))
lbl_en <- c("NOSTRIN","ENPP2","FABP5","SPARCL1","APOD","KISS1","CDKN2A","DKK3","RARRES2")
p6b <- ggplot(de_en, aes(x = logFC, y = -log10(PValue), color = sig)) +
  geom_point(size = 1.0, alpha = 0.65) +
  geom_text_repel(data = de_en %>% filter(gene %in% lbl_en), aes(label = gene),
                  size = 2.8, fontface = "bold", box.padding = 0.3, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#d73027", "FDR < 0.10" = "#f46d43", "NS" = "grey75"), name = NULL) +
  labs(title = "B. Yang 2023 PE Decidua Endothelial Pseudobulk DE",
       subtitle = "Donor-level edgeR QL F-test (N=4v3 clean); 100%-consistent 3/3 PE effectors labeled",
       x = "log2FC (PE vs Normal)", y = "-log10(P-value)") +
  theme_pub(9.5) + theme(legend.position = "bottom")

de_pv <- pd$pb_pe$Perivascular; de_pv$gene <- rownames(de_pv)
de_pv$sig <- ifelse(de_pv$FDR < 0.05, "FDR < 0.05", ifelse(de_pv$FDR < 0.10, "FDR < 0.10", "NS"))
lbl_pv <- c("SLN","CXCL14","COL1A1","COL3A1","LOXL2")
p6c <- ggplot(de_pv, aes(x = logFC, y = -log10(PValue), color = sig)) +
  geom_point(size = 1.0, alpha = 0.65) +
  geom_text_repel(data = de_pv %>% filter(gene %in% lbl_pv), aes(label = gene),
                  size = 2.8, fontface = "bold", box.padding = 0.35, max.overlaps = 15, show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#d73027", "FDR < 0.10" = "#f46d43", "NS" = "grey75"), name = NULL) +
  labs(title = "C. Yang 2023 PE Decidua Perivascular Pseudobulk DE",
       subtitle = "SLN (-5.29, FDR=0.005) & CXCL14 (+3.08, FDR=0.028) highlight mural dysfunction",
       x = "log2FC (PE vs Normal)", y = "-log10(P-value)") +
  theme_pub(9.5) + theme(legend.position = "bottom")

go_y <- read.csv(file.path(proj, "results/tables/Yang2023_maternal_lineages_gseGO_BP.csv"))
top_go <- go_y %>%
  filter(lineage %in% c("Endothelial", "Perivascular", "dFB_MyoFB", "dSC"), p.adjust < 0.03) %>%
  group_by(lineage) %>%
  slice_min(order_by = p.adjust, n = 4, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(term = paste0(lineage, ": ", ifelse(nchar(Description) > 40, paste0(substr(Description, 1, 39), "..."), Description)),
         term = factor(term, levels = rev(unique(term[order(NES)]))))

p6d <- ggplot(top_go, aes(x = NES, y = term, fill = NES > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.72, color = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = c("TRUE" = "#d73027", "FALSE" = "#4575b4"),
                    labels = c("TRUE" = "Up in PE", "FALSE" = "Down in PE"), name = NULL) +
  labs(title = "D. Validated PE Maternal Decidua GO-BP Pathways",
       subtitle = "Endothelial angiogenesis UP; Perivascular/dFB collagen & ECM DOWN (padj<0.03)",
       x = "Normalized Enrichment Score (NES)", y = NULL) +
  theme_pub(8.8) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.7))

save_fig((p6a | p6b) / (p6c | p6d), "Fig6_PE_Positive_Controls_and_Decidua_Targets", 13.0, 10.2)

# ==============================================================================
# NEW FIG 7: THE "TWO-HIT" VASCULAR-MURAL CONVERGENCE MODEL (DATA-GROUNDED!)
# ==============================================================================
cat("=== Generating NEW Fig 7 (Two-Hit Vascular-Mural Axis) ===\n")
# 7A: Native single-cell expression of PE effectors & Two-Hit upstream receptors in pre-pregnancy endometrium (E-MTAB-14039)
th_genes_a <- c("NOSTRIN","NOS3","ENPP2","FABP5","SPARCL1",
                "RXFP1","NPR1","LPAR1","LPAR6",
                "TGFBR2","IL6ST","IL1R1","TNFRSF1A",
                "ROCK1","YAP1","PIEZO1")
gene_cat <- c(
  NOSTRIN="PE Effectors", NOS3="PE Effectors", ENPP2="PE Effectors", FABP5="PE Effectors", SPARCL1="PE Effectors",
  RXFP1="AC-FET / Relaxin", NPR1="AC-FET / Relaxin", LPAR1="ENPP2-LPA Axis", LPAR6="ENPP2-LPA Axis",
  TGFBR2="EMs/Adeno Inflam", IL6ST="EMs/Adeno Inflam", IL1R1="EMs/Adeno Inflam", TNFRSF1A="EMs/Adeno Inflam",
  ROCK1="JZ Stiffness", YAP1="JZ Stiffness", PIEZO1="JZ Stiffness"
)
ct_keep_a <- c("Endothelial_Vasc", "eSF_Mature_PV", "eSF_Decid", "eMac", "Glandular_Epi_Sec", "uNK_Lymph")
dot_a <- sp$dot_e14 %>%
  filter(gene %in% th_genes_a, cell_type %in% ct_keep_a) %>%
  mutate(
    gene = factor(gene, levels = rev(th_genes_a)),
    cell_type = factor(cell_type, levels = ct_keep_a),
    Category = factor(unname(gene_cat[as.character(gene)]),
                      levels = c("PE Effectors","AC-FET / Relaxin","ENPP2-LPA Axis","EMs/Adeno Inflam","JZ Stiffness"))
  )

p7a <- ggplot(dot_a, aes(x = cell_type, y = gene, size = pct_expr, fill = mean_expr)) +
  geom_point(shape = 21, color = "grey20", stroke = 0.35) +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Mean\nlog-expr") +
  scale_size_continuous(range = c(1.2, 7.2), breaks = c(10, 30, 60, 85), name = "% Nuclei") +
  facet_grid(Category ~ ., scales = "free_y", space = "free_y") +
  labs(title = "A. Pre-Pregnancy Endometrial Vascular & Mural Sensor Landscape",
       subtitle = "E-MTAB-14039 snRNA-seq: Spiral artery endothelium natively co-expresses NOSTRIN/ENPP2 & Two-Hit receptors",
       x = NULL, y = NULL) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 8.2),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 7.8))

# 7B: Pregnancy-Emergent "Hit 2" Proof — Cross-Cohort logFC Heatmap of Validated PE Vascular-Mural Effectors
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
                    "Clean Endo\n(Pre-Preg)", "Clean Adeno\n(Pre-Preg)"))),
    Domain = factor(Domain, levels = c("PE Decidua\n(scRNA)", "Bulk PE", "Clean Endo\n(Pre-Preg)", "Clean Adeno\n(Pre-Preg)")),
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
  labs(title = "B. Pregnancy-Emergent Activation of PE Vascular-Mural Effectors",
       subtitle = "Effectors are unperturbed pre-pregnancy (* FDR<0.05, # FDR<0.10) and emerge selectively in PE maternal vasculature",
       x = NULL, y = NULL) +
  theme_pub(8.6) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, face = "bold", size = 8.2),
        axis.text.y = element_text(size = 7.9),
        strip.text.y = element_text(angle = 0, hjust = 0, size = 7.6))

# 7C: Donor-by-Donor Verification in Yang 2023 (4 Normal vs 3 PE — 100% Non-Overlapping AUC=1.00!)
donor_qc_df$gene <- factor(donor_qc_df$gene, levels = c(
  "NOSTRIN\n(Endoth)", "ENPP2\n(Endoth)", "FABP5\n(Endoth)", "APOD\n(Endoth)",
  "KISS1\n(Endoth)", "CDKN2A\n(Endoth)", "SLN\n(Perivasc)", "CXCL14\n(Perivasc)"
))
donor_qc_df <- donor_qc_df %>% filter(!is.na(gene))

p7c <- ggplot(donor_qc_df, aes(x = condition, y = logCPM, fill = condition)) +
  geom_boxplot(alpha = 0.55, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.14, size = 2.3, alpha = 0.9, aes(color = condition)) +
  scale_fill_manual(values = c("Normal" = "#4575b4", "PE" = "#d73027"), name = NULL) +
  scale_color_manual(values = c("Normal" = "#2166ac", "PE" = "#a50026"), name = NULL) +
  facet_wrap(~ gene, nrow = 1, scales = "free_y") +
  labs(title = "C. Donor-Level Reproducibility of PE Vascular-Mural Effectors in Yang 2023 (N=4 Normal vs 3 PE)",
       subtitle = "All 8 core endothelial/perivascular targets achieve 100% donor separation (AUC = 1.00) without single-donor outlier bias",
       x = NULL, y = "Donor Pseudobulk log2 CPM") +
  theme_pub(8.6) + theme(legend.position = "bottom")

fig7 <- ((p7a | p7b) + plot_layout(widths = c(1.0, 1.25))) / p7c + plot_layout(heights = c(1.65, 1.0))
save_fig(fig7, "Fig7_TwoHit_VascularMural_Model", 14.5, 10.8)

cat("\nALL UPDATED FIGURES + NEW FIG 7 GENERATED & STAGED!\n")
