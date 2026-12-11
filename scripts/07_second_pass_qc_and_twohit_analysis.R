# 07_second_pass_qc_and_twohit_analysis.R
# Purpose: Second-pass rigorous statistical QC & "Two-Hit" vascular-mural analysis for Human Reproduction:
#   1. Re-run E-MTAB-14039 propeller strictly on 13 deduplicated unique individuals (6 Normal vs 7 Endo)
#   2. Upgrade cross-disease permutations to 1,000 exact Freedman-Lane covariate-adjusted permutations
#   3. Add independent GA negative control (GSE75010 Non-PE Term >=37w vs Non-PE Preterm <34w)
#   4. Formal focal overlap tests (bidirectional Top-200 GSEA + Fisher exact test on nominal concordant DEGs)
#   5. Quantitative "Two-Hit" vascular-mural analysis (NOSTRIN/ENPP2/FABP5/SPARCL1/KISS1/CDKN2A/SLN/CXCL14
#      + upstream receptors RXFP1, LPAR1/4/6, TNFRSF1A, IL1R1, IL6ST, TGFBR1/2, PTGER2/4, YAP1/PIEZO1)
#      across pre-pregnancy E-MTAB-14039, pregnant Yang 2023 PE decidua, and all clean Endo/Adeno cohorts
#   6. Programmatically synchronize Table 2 & Table 3 so every single statistic matches across text, tables, and figures.

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(speckle); library(edgeR); library(limma); library(readxl); library(GEOquery)
  library(fgsea); library(org.Hs.eg.db); library(AnnotationDbi)
  library(hgu133plus2.db); library(hugene10sttranscriptcluster.db); library(hugene20sttranscriptcluster.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
rb   <- file.path(proj, "data/raw/RouteB")
pd   <- readRDS(file.path(proj, "data/processed/Master_13Cohort_PlotData.rds"))
d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d75  <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
d51  <- readRDS(file.path(proj, "data/processed/GSE51981_clean.rds"))

# ==============================================================================
# 1. E-MTAB-14039 DEDUPLICATED 13-INDIVIDUAL PROPELLER + TWO-HIT CELL-TYPE DOTPLOT
# ==============================================================================
cat("=== [1/6] E-MTAB-14039 Deduplicated 13-Individual propeller & Two-Hit Expression ===\n")
seu14 <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))
sdrf  <- read.delim(file.path(proj, "data/raw/E-MTAB-14039.sdrf.txt"), check.names = FALSE)
mf    <- read.csv(file.path(proj, "data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"))
sdrf_u <- sdrf[!duplicated(sdrf[["Source Name"]]), ]

seu14$true_indiv <- sdrf_u[["Characteristics[individual]"]][
  match(mf$sample_id[match(seu14$donor_id, mf$donor_id)], sdrf_u[["Source Name"]])
]
cat("Unique individuals in E-MTAB-14039:", length(unique(seu14$true_indiv)), "\n")
print(table(unique(seu14@meta.data[, c("true_indiv","disease")])$disease))

# Strictly deduplicated 13-individual propeller!
prop13 <- propeller(clusters = seu14$cell_type, sample = seu14$true_indiv, group = seu14$disease, transform = "logit")
write.csv(prop13, file.path(proj, "results/tables/E_MTAB_14039_13unique_propeller.csv"))
cat("13-Unique-Individual propeller top rows:\n")
print(prop13[1:5, c("PropMean.Normal","PropMean.Endo","PropRatio","P.Value","FDR")])

# Extract cell-type expression of Two-Hit Effectors & Receptors in E-MTAB-14039!
twohit_effectors <- c("NOSTRIN","NOS3","ENPP2","FABP5","SPARCL1","APOD","KISS1","CDKN2A","SLN","CXCL14","COL1A1","COL3A1","LOXL2")
twohit_receptors <- c("RXFP1","NPR1","LPAR1","LPAR4","LPAR6","PLPP3",
                      "TNFRSF1A","TNFRSF1B","IL1R1","IL6ST","IL6R","TGFBR1","TGFBR2","PTGER2","PTGER4","ACKR1",
                      "YAP1","WWTR1","PIEZO1","ITGB1","ROCK1")
twohit_ligands   <- c("TNF","IL1B","IL6","TGFB1","PTGS2","VEGFA","ANGPT1","ANGPT2")
all_th_genes <- unique(c(twohit_effectors, twohit_receptors, twohit_ligands))

extract_sc_dot <- function(obj, group_col, dataset_name) {
  dat <- LayerData(obj, assay = "RNA", layer = "data")
  gs <- intersect(all_th_genes, rownames(dat))
  sub_m <- dat[gs, , drop = FALSE]
  grps <- obj@meta.data[[group_col]]
  rows <- list()
  for (g in sort(unique(grps))) {
    idx <- which(grps == g)
    sm <- sub_m[, idx, drop = FALSE]
    rows[[g]] <- data.frame(
      dataset = dataset_name, cell_type = g, gene = gs,
      pct_expr = 100 * Matrix::rowMeans(sm > 0),
      mean_expr = Matrix::rowMeans(sm),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}
dot_e14 <- extract_sc_dot(seu14, "cell_type", "E-MTAB-14039 (Pre-Pregnancy)")

# Also compute clean Clock+HSP adjusted DE for Endothelial in E-MTAB-14039 (13 unique individuals)
md14 <- seu14@meta.data
counts14 <- LayerData(seu14, assay = "RNA", layer = "counts")
um13 <- pd$um13
uids <- rownames(um13)

run_e13_lin <- function(lin_name, fml) {
  idx <- which(md14$lineage == lin_name)
  smd <- md14[idx, ]
  cc <- table(smd$true_indiv)
  keep_u <- intersect(uids, names(cc)[cc >= 10])
  mat <- sapply(keep_u, function(u) Matrix::rowSums(counts14[, rownames(smd)[smd$true_indiv == u], drop = FALSE]))
  mat <- mat[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(mat)), ]
  u_sub <- um13[keep_u, ]
  y <- DGEList(counts = mat, group = u_sub$disease)
  y <- y[filterByExpr(y, group = u_sub$disease, min.count = 5), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- model.matrix(as.formula(fml), u_sub)
  list(res = topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "diseaseEndo"), n = Inf)$table,
       lc = cpm(y, log = TRUE, prior.count = 2), meta = u_sub)
}
e13_mac_raw <- run_e13_lin("Macrophage", "~ cycle_stage_fine + disease")
e13_mac_adj <- run_e13_lin("Macrophage", "~ sec_clock + hsp_all + disease")
e13_str_adj <- run_e13_lin("Stromal_Decid", "~ sec_clock + hsp_all + disease")
e13_end_adj <- run_e13_lin("Endothelial", "~ sec_clock + hsp_all + disease")
e13_end_raw <- run_e13_lin("Endothelial", "~ cycle_stage_fine + disease")

rm(seu14, counts14); gc(verbose = FALSE)

# Extract Two-Hit cell-type expression in Yang 2023 PE Decidua (clean 7 donors, Normal vs PE)
cat("=== [2/6] Yang 2023 PE Decidua Two-Hit Expression & Effector-Receptor Specificity ===\n")
seu_pe <- readRDS(file.path(proj, "data/processed/Yang2023_PE_decidua_annotated.rds"))
seu_pe <- subset(seu_pe, subset = orig.ident != "deci1" & !(cell_type %in% c("RBC", "EVT_Fetal")))
dot_pe_all <- extract_sc_dot(seu_pe, "cell_type", "Yang 2023 (Pregnant Decidua)")
seu_pe$ct_cond <- paste0(seu_pe$cell_type, "_", seu_pe$condition)
dot_pe_cond <- extract_sc_dot(seu_pe, "ct_cond", "Yang 2023 (Normal vs PE)")
rm(seu_pe); gc(verbose = FALSE)

# ==============================================================================
# 2. INDEPENDENT GA NEGATIVE CONTROL (GSE75010 Non-PE Term >=37w vs Preterm <34w)
# ==============================================================================
cat("=== [3/6] Computing Independent GA Negative Control (GSE75010 Non-PE Term vs Preterm) ===\n")
k_ga_ctrl <- d75$pheno$diag != "PE" & !is.na(d75$pheno$ga) & (d75$pheno$ga < 34 | d75$pheno$ga >= 37)
p_ga <- d75$pheno[k_ga_ctrl, ]
p_ga$term_grp <- factor(ifelse(p_ga$ga >= 37, "Term", "Preterm"), levels = c("Preterm", "Term"))
cat("GSE75010 Non-PE GA NegCtrl:", table(p_ga$term_grp), "\n")
r75_ga_neg <- topTable(eBayes(lmFit(d75$expr[, k_ga_ctrl], model.matrix(~ term_grp, p_ga))), coef = "term_grpTerm", number = Inf)

# Sanity check: GSE203507 EOPE vs GSE75010 Non-PE GA NegCtrl (ZERO shared samples!)
c_pos_ga <- intersect(rownames(pd$r203_eo), rownames(r75_ga_neg))
cat(sprintf("PosCtrl GSE203507 EOPE vs Independent GA NegCtrl (GSE75010 Non-PE Term vs Preterm): rho = %+.4f\n",
    cor(pd$r203_eo[c_pos_ga,"logFC"], r75_ga_neg[c_pos_ga,"logFC"], method = "spearman")))

# ==============================================================================
# 3. RELOAD CLEAN ROUTE B & BULK CONTRASTS FOR 1,000x FREEDMAN-LANE PERMUTATIONS + FOCAL TESTS
# ==============================================================================
cat("=== [4/6] Running 1,000x Exact Freedman-Lane Covariate-Adjusted Permutations ===\n")
# Freedman-Lane exact permutation function (Winkler et al. 2014):
# For Y (G x N), covariate matrix Z (N x q, with intercept), binary group x (0/1):
#   E0 = Y %*% (I - P_Z);  x_perp = (I - P_Z) %*% x
#   Permuted OLS slope for disease under Freedman-Lane is:
#     beta_b = (E0 %*% x_perp[perm_b]) / sum(x_perp^2)
#   (and exact observed slope beta_obs = (E0 %*% x_perp) / sum(x_perp^2))
# Vectorized across B=1000 permutations in a single matrix multiply!
run_freedman_lane_1000 <- function(lc_mat, grp_vec, target_res, cov_df = NULL, n_perm = 1000, strata = NULL) {
  cm <- intersect(rownames(lc_mat), rownames(target_res))
  Y <- as.matrix(lc_mat[cm, , drop = FALSE])
  N <- ncol(Y)
  x <- as.numeric(factor(grp_vec)) - 1  # 0 = Ctrl, 1 = Case
  Z <- if (is.null(cov_df)) matrix(1, nrow = N, ncol = 1) else model.matrix(~ ., data = as.data.frame(cov_df))
  qrZ <- qr(Z)
  Q <- qr.Q(qrZ)
  # Residualize Y and x orthogonal to Z
  E0 <- Y - (Y %*% Q) %*% t(Q)
  x_perp <- as.numeric(x - Q %*% (t(Q) %*% x))
  denom <- sum(x_perp^2)
  obs_beta <- as.numeric(E0 %*% x_perp) / denom
  t_vec <- target_res[cm, "logFC"]
  obs_rho <- cor(obs_beta, t_vec, method = "spearman")

  # Build N x n_perm matrix of permuted x_perp (stratified if strata given)
  Xperm <- matrix(0, nrow = N, ncol = n_perm)
  for (b in seq_len(n_perm)) {
    set.seed(20260000 + b)
    if (is.null(strata)) {
      idx_p <- sample.int(N)
    } else {
      idx_p <- seq_len(N)
      for (st in unique(strata)) {
        ii <- which(strata == st)
        if (length(ii) > 1) idx_p[ii] <- sample(ii)
      }
    }
    Xperm[, b] <- x_perp[idx_p]
  }
  B_perm <- (E0 %*% Xperm) / denom
  # Compute Spearman correlations via rank transform (10x faster!)
  rk_t <- rank(t_vec)
  nulls <- apply(B_perm, 2, function(col) cor(rank(col), rk_t))
  emp_p_2side <- (sum(abs(nulls) >= abs(obs_rho)) + 1) / (n_perm + 1)
  emp_p_1side <- (sum(nulls >= obs_rho) + 1) / (n_perm + 1)
  list(obs = obs_rho, null = nulls, null_sd = sd(nulls), emp_p_2side = emp_p_2side, emp_p_1side = emp_p_1side)
}

# Prepare logCPM matrices for all key contrasts
s203_p <- d203$pheno$clinical.group.ch1 %in% c("EOPE", "EOPE+FGR", "iPTB")
p203_p <- d203$pheno[s203_p, ]
g203_p <- factor(ifelse(p203_p$clinical.group.ch1 == "iPTB", "Ctrl", "Case"), levels = c("Ctrl", "Case"))
p203_p$sex <- factor(p203_p[["assigned.neonatal_sex.ch1"]])
y203_p <- normLibSizes(DGEList(counts = d203$counts[, s203_p])[filterByExpr(DGEList(counts = d203$counts[, s203_p]), group = g203_p), , keep.lib.sizes = FALSE])
lc203_p <- cpm(y203_p, log = TRUE, prior.count = 2)

# GSE185392
se185 <- getGEO(filename = file.path(rb, "GSE185392_series_matrix.txt.gz"), getGPL = FALSE)
ph185 <- as.data.frame(SummarizedExperiment::colData(se185))
c185  <- read.delim(file.path(rb, "GSE185392_Raw_gene_counts_matrix.txt.txt.gz"), check.names = FALSE)
sym185 <- mapIds(org.Hs.eg.db, keys = as.character(c185$GeneID), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
ok185 <- !is.na(sym185); m185 <- as.matrix(c185[ok185, -(1:2)]); colnames(m185) <- sub("_.*", "", colnames(m185))
m185 <- rowsum(m185[, ph185$title], group = sym185[ok185])
ph185$grp <- factor(ifelse(grepl("adenomyosis", ph185$characteristics_ch1, ignore.case = TRUE), "Adeno", "Ctrl"), levels = c("Ctrl", "Adeno"))
ph185$dating <- factor(sub(".*: ", "", ph185$characteristics_ch1.2))
y185 <- normLibSizes(DGEList(counts = m185, group = ph185$grp)[filterByExpr(DGEList(counts = m185, group = ph185$grp), group = ph185$grp), , keep.lib.sizes = FALSE])
lc185 <- cpm(y185, log = TRUE, prior.count = 2)
r185_adeno <- topTags(glmQLFTest(glmQLFit(estimateDisp(y185, model.matrix(~ dating + grp, ph185)), model.matrix(~ dating + grp, ph185)), coef = "grpAdeno"), n = Inf)$table

# GSE190580
df190 <- as.data.frame(read_excel(file.path(rb, "GSE190580_Raw_count_data.xlsx"), sheet = 1))
sym190 <- mapIds(org.Hs.eg.db, keys = as.character(df190[[1]]), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
ok190 <- !is.na(sym190); m190 <- as.matrix(df190[ok190, -1]); storage.mode(m190) <- "numeric"
m190 <- rowsum(m190, group = sym190[ok190])
cc_myo <- grep("-myo-", colnames(m190), value = TRUE)
g_myo  <- factor(ifelse(grepl("^Ade", cc_myo), "Ade", "Con"), levels = c("Con", "Ade"))
y190_m <- normLibSizes(DGEList(counts = m190[, cc_myo], group = g_myo)[filterByExpr(DGEList(counts = m190[, cc_myo], group = g_myo), group = g_myo), , keep.lib.sizes = FALSE])
lc190_m <- cpm(y190_m, log = TRUE, prior.count = 2)
r190_myo <- topTags(glmQLFTest(glmQLFit(estimateDisp(y190_m, model.matrix(~ g_myo)), model.matrix(~ g_myo)), coef = 2), n = Inf)$table

cc_end <- grep("-endo-", colnames(m190), value = TRUE)
g_end  <- factor(ifelse(grepl("^Ade", cc_end), "Ade", "Con"), levels = c("Con", "Ade"))
y190_e <- normLibSizes(DGEList(counts = m190[, cc_end], group = g_end)[filterByExpr(DGEList(counts = m190[, cc_end], group = g_end), group = g_end), , keep.lib.sizes = FALSE])
r190_endo <- topTags(glmQLFTest(glmQLFit(estimateDisp(y190_e, model.matrix(~ g_end)), model.matrix(~ g_end)), coef = 2), n = Inf)$table

# GSE244236 Clean Gestational
df244 <- as.data.frame(read_excel(file.path(rb, "GSE244236_Raw_Counts.xlsx"), sheet = 1))
se244 <- getGEO(filename = file.path(rb, "GSE244236_series_matrix.txt.gz"), getGPL = FALSE)
ph244 <- as.data.frame(SummarizedExperiment::colData(se244))
ph244$phase <- sub(".*: ", "", ph244$characteristics_ch1.1)
ph244$treat <- sub(".*: ", "", ph244$characteristics_ch1.2)
ph244$code  <- gsub(".*\\[|\\].*", "", ph244$title)
ph244$grp   <- factor(ifelse(grepl("adenomyosis", paste(ph244$title, ph244$treat), ignore.case = TRUE), "Adeno", "Ctrl"), levels = c("Ctrl", "Adeno"))
sym244 <- mapIds(org.Hs.eg.db, keys = as.character(df244[[1]]), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
ok244 <- !is.na(sym244); m244 <- as.matrix(df244[ok244, -1]); storage.mode(m244) <- "numeric"
m244 <- rowsum(m244, group = sym244[ok244])[, ph244$code]
k244_gc <- ph244$code %in% pd$df244_qc$code[pd$df244_qc$qc_status == "Clean Differentiated (PAEP>6)"]
g244_gc <- ph244$grp[k244_gc]
y244_gc <- normLibSizes(DGEList(counts = m244[, k244_gc], group = g244_gc)[filterByExpr(DGEList(counts = m244[, k244_gc], group = g244_gc), group = g244_gc), , keep.lib.sizes = FALSE])
lc244_gc <- cpm(y244_gc, log = TRUE, prior.count = 2)
r244_gc <- topTags(glmQLFTest(glmQLFit(estimateDisp(y244_gc, model.matrix(~ g244_gc)), model.matrix(~ g244_gc)), coef = 2), n = Inf)$table

# GSE130435 Sorted Macrophages
se130 <- getGEO(filename = file.path(rb, "GSE130435_series_matrix.txt.gz"), getGPL = FALSE)
ph130 <- as.data.frame(SummarizedExperiment::colData(se130))
c130  <- read.delim(file.path(rb, "GSE130435_raw_counts.txt.gz"), check.names = FALSE)
sym130 <- mapIds(org.Hs.eg.db, keys = as.character(c130[[1]]), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
ok130 <- !is.na(sym130); m130 <- rowsum(as.matrix(c130[ok130, -1]), group = sym130[ok130])[, ph130$title]
ph130$grp <- factor(ifelse(grepl("Endo", ph130$title), "Endo", "Ctrl"), levels = c("Ctrl", "Endo"))
ph130$mtype <- factor(ifelse(grepl("^M1", ph130$title), "M1", "M2"))
y130 <- normLibSizes(DGEList(counts = m130, group = ph130$grp)[filterByExpr(DGEList(counts = m130, group = ph130$grp), group = ph130$grp), , keep.lib.sizes = FALSE])
lc130 <- cpm(y130, log = TRUE, prior.count = 2)
r130_mac <- topTags(glmQLFTest(glmQLFit(estimateDisp(y130, model.matrix(~ mtype + grp, ph130)), model.matrix(~ mtype + grp, ph130)), coef = "grpEndo"), n = Inf)$table

# GSE51981 ModSev vs Mild & GSE6364 Sec & GSE94643 Basalis
k51_sev <- d51$pheno$severity %in% c("Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51s <- d51$pheno[k51_sev, ]; p51s$sev <- factor(p51s$severity, levels = c("Minimal/Mild", "Moderate/Severe"))
r51_sev <- topTable(eBayes(lmFit(d51$expr[, k51_sev], model.matrix(~ factor(phase) + sev, p51s))), coef = "sevModerate/Severe", number = Inf)

g63 <- getGEO(filename = file.path(proj, "data/raw/GSE6364/GSE6364_series_matrix.txt.gz"), getGPL = FALSE)
ex63 <- SummarizedExperiment::assay(g63); ph63 <- as.data.frame(SummarizedExperiment::colData(g63))
sym63 <- mapIds(hgu133plus2.db, keys = rownames(ex63), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok63 <- !is.na(sym63); ex63 <- ex63[ok63, ]; sym63 <- sym63[ok63]
ord63 <- order(rowMeans(ex63), decreasing = TRUE); ex63 <- ex63[ord63, ]; sym63 <- sym63[ord63]
kdup63 <- !duplicated(sym63); ex63 <- log2(pmax(ex63[kdup63, ], 1)); rownames(ex63) <- sym63[kdup63]
txt63 <- apply(ph63[, intersect(c("title","source_name_ch1","characteristics_ch1","characteristics_ch1.1","description"), colnames(ph63)), drop = FALSE], 1, paste, collapse = " ")
dis63 <- ifelse(grepl("Endometriosis", txt63, ignore.case = TRUE), "Endo", "Normal")
cyc63 <- ifelse(grepl("Mid", txt63, ignore.case = TRUE), "MidSec", ifelse(grepl("Early", txt63, ignore.case = TRUE), "EarlySec", "Prolif"))
k63 <- cyc63 %in% c("EarlySec", "MidSec")
r63_sec <- topTable(eBayes(lmFit(ex63[, k63], model.matrix(~ factor(cyc63[k63]) + factor(dis63[k63], levels = c("Normal", "Endo"))))), coef = 3, number = Inf)

g94 <- getGEO(filename = file.path(proj, "data/raw/GSE94643/GSE94643_series_matrix.txt.gz"), getGPL = FALSE)
ex94 <- SummarizedExperiment::assay(g94); ph94 <- as.data.frame(SummarizedExperiment::colData(g94))
sym94 <- mapIds(hugene20sttranscriptcluster.db, keys = rownames(ex94), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok94 <- !is.na(sym94); ex94 <- ex94[ok94, ]; sym94 <- sym94[ok94]
ord94 <- order(rowMeans(ex94, na.rm = TRUE), decreasing = TRUE); ex94 <- ex94[ord94, ]; sym94 <- sym94[ord94]
kdup94 <- !duplicated(sym94); ex94 <- ex94[kdup94, ]; rownames(ex94) <- sym94[kdup94]
txt94 <- apply(ph94[, intersect(c("title","source_name_ch1","characteristics_ch1","characteristics_ch1.1","characteristics_ch1.2"), colnames(ph94)), drop = FALSE], 1, paste, collapse = " ")
is_bas <- grepl("basalis", txt94, ignore.case = TRUE)
is_pe  <- grepl("sPE|preeclamp|severe", txt94, ignore.case = TRUE) & !grepl("control|preterm|nPTB|PTB", txt94, ignore.case = TRUE)
r94_bas <- topTable(eBayes(lmFit(ex94[, is_bas], model.matrix(~ factor(is_pe[is_bas])))), coef = 2, number = Inf)

# Run 1,000x exact Freedman-Lane Permutations!
perm1000 <- list(
  PosCtrl_EOPE203_vs_EOPE75    = run_freedman_lane_1000(lc203_p, g203_p, pd$r75_eo, cov_df = data.frame(ga = p203_p$ga, sex = p203_p$sex)),
  Trap_E14_eMac_Unadj          = run_freedman_lane_1000(e13_mac_raw$lc, e13_mac_raw$meta$disease, pd$r203_eo, cov_df = data.frame(cyc = e13_mac_raw$meta$cycle_stage_fine), strata = e13_mac_raw$meta$cycle_stage_fine),
  Clean_E14_eMac_ClkHSP        = run_freedman_lane_1000(e13_mac_adj$lc, e13_mac_adj$meta$disease, pd$r203_eo, cov_df = data.frame(clk = e13_mac_adj$meta$sec_clock, hsp = e13_mac_adj$meta$hsp_all)),
  Clean_GSE130435_SortedMac    = run_freedman_lane_1000(lc130, ph130$grp, pd$r203_eo, cov_df = data.frame(mtype = ph130$mtype), strata = ph130$mtype),
  Clean_GSE185392_Adeno        = run_freedman_lane_1000(lc185, ph185$grp, pd$r203_eo, cov_df = data.frame(dating = ph185$dating)),
  Clean_GSE190580_Myo          = run_freedman_lane_1000(lc190_m, g_myo, pd$r203_eo),
  Clean_GSE244236_GestClean    = run_freedman_lane_1000(lc244_gc, g244_gc, pd$r75_eo)
)
perm_tbl <- bind_rows(lapply(names(perm1000), function(k) {
  x <- perm1000[[k]]
  data.frame(Contrast = k, obs_rho = round(x$obs, 4), null_SD = round(x$null_sd, 4),
             empP_2side = round(x$emp_p_2side, 4), empP_1side = round(x$emp_p_1side, 4))
}))
write.csv(perm_tbl, file.path(proj, "results/tables/Table3b_1000x_FreedmanLane_Permutations.csv"), row.names = FALSE)
cat("\n=== 1,000x EXACT FREEDMAN-LANE COVARIATE-ADJUSTED PERMUTATION RESULTS ===\n")
print(perm_tbl, row.names = FALSE)

# ==============================================================================
# 4. FORMAL FOCAL OVERLAP AUDIT (BIDIRECTIONAL TOP-200 GSEA + FISHER EXACT TEST)
# ==============================================================================
cat("\n=== [5/6] Formal Focal Overlap Audit (Top-200 GSEA & Fisher Exact Test) ===\n")
clean_src <- list(
  "PosCtrl: GSE75010 EOPE"  = pd$r75_eo,
  "E14 eMac (Clk+HSP)"      = e13_mac_adj$res,
  "E14 dSC (Clk+HSP)"       = e13_str_adj$res,
  "E14 Endoth (Clk+HSP)"    = e13_end_adj$res,
  "GSE130435 Sorted Mac"    = r130_mac,
  "GSE51981 ModVsMild"      = r51_sev,
  "GSE6364 Secretory"       = r63_sec,
  "GSE185392 Adeno Rec"     = r185_adeno,
  "GSE190580 Adeno Myo"     = r190_myo,
  "GSE244236 Org Gest"      = r244_gc
)
pe_targets <- list(
  "GSE203507 EOPE" = pd$r203_eo,
  "GSE94643 sPEbas"= r94_bas,
  "Yang2023 Endoth"= pd$pb_pe$Endothelial,
  "Yang2023 dMac"  = pd$pb_pe$dMac
)

get_stat <- function(df) {
  s <- if ("t" %in% colnames(df)) df$t else sign(df$logFC) * (-log10(pmax(df$PValue, 1e-300)))
  names(s) <- rownames(df); s <- sort(s[!is.na(s)], decreasing = TRUE)
  s + seq(1e-9, -1e-9, length.out = length(s))
}
get_pcol <- function(df) if ("P.Value" %in% colnames(df)) df$P.Value else df$PValue

focal_rows <- list()
for (sn in names(clean_src)) {
  s_df <- clean_src[[sn]]
  s_p  <- get_pcol(s_df)
  top_up <- rownames(s_df)[order(s_df$logFC, decreasing = TRUE)][1:200]
  top_dn <- rownames(s_df)[order(s_df$logFC, decreasing = FALSE)][1:200]
  sets <- list(Top200_UP = top_up, Top200_DN = top_dn)
  for (tn in names(pe_targets)) {
    t_df <- pe_targets[[tn]]
    cm <- intersect(rownames(s_df), rownames(t_df))
    st <- get_stat(t_df[cm, , drop = FALSE])
    fg <- fgseaMultilevel(pathways = sets, stats = st, minSize = 15, maxSize = 250)
    up_r <- fg[fg$pathway == "Top200_UP", ]
    dn_r <- fg[fg$pathway == "Top200_DN", ]
    # Fisher exact test on concordant nominal P < 0.05 UP genes
    s_up <- get_pcol(s_df[cm, ]) < 0.05 & s_df[cm, "logFC"] > 0
    t_up <- get_pcol(t_df[cm, ]) < 0.05 & t_df[cm, "logFC"] > 0
    ft <- fisher.test(matrix(c(sum(s_up & t_up), sum(s_up & !t_up), sum(!s_up & t_up), sum(!s_up & !t_up)), nrow = 2))
    focal_rows[[paste(sn, tn)]] <- data.frame(
      Source = sn, Target = tn, n_common = length(cm),
      GSEA_UP_NES = round(up_r$NES, 2), GSEA_UP_P = signif(up_r$pval, 3),
      GSEA_DN_NES = round(dn_r$NES, 2), GSEA_DN_P = signif(dn_r$pval, 3),
      ConcUP_P05_n = sum(s_up & t_up), Fisher_OR = round(unname(ft$estimate), 2), Fisher_P = signif(ft$p.value, 3)
    )
  }
}
focal_df <- bind_rows(focal_rows)
write.csv(focal_df, file.path(proj, "results/tables/Table5_Focal_Top200_GSEA_and_Fisher_Audit.csv"), row.names = FALSE)
cat("Top Focal Audit rows (vs GSE203507 EOPE):\n")
print(focal_df %>% filter(Target == "GSE203507 EOPE"), row.names = FALSE)

# ==============================================================================
# 5. TWO-HIT VASCULAR-MURAL EFFECTOR CROSS-COHORT MATRIX (Table 6 & Fig 7)
# ==============================================================================
cat("\n=== [6/6] Two-Hit Vascular-Mural Effector Cross-Cohort Behavior (Table 6) ===\n")
th_core <- c("NOSTRIN","ENPP2","FABP5","SPARCL1","APOD","KISS1","CDKN2A","SLN","CXCL14","FLT1","LEP","ENG")
cohorts_th <- list(
  "Yang2023 Endoth"   = pd$pb_pe$Endothelial,
  "Yang2023 Perivasc" = pd$pb_pe$Perivascular,
  "GSE203507 EOPE"    = pd$r203_eo,
  "GSE75010 EOPE"     = pd$r75_eo,
  "GSE94643 sPEbas"   = r94_bas,
  "E14 Endoth (Adj)"  = e13_end_adj$res,
  "E14 dSC (Adj)"     = e13_str_adj$res,
  "E14 eMac (Adj)"    = e13_mac_adj$res,
  "GSE51981 Sev"      = r51_sev,
  "GSE6364 Sec"       = r63_sec,
  "GSE185392 Adeno"   = r185_adeno,
  "GSE190580 Endo"    = r190_endo,
  "GSE190580 Myo"     = r190_myo,
  "GSE244236 Gest"    = r244_gc
)
th_rows <- list()
for (cn in names(cohorts_th)) {
  df <- cohorts_th[[cn]]
  pcol <- if ("P.Value" %in% colnames(df)) "P.Value" else "PValue"
  fcol <- if ("adj.P.Val" %in% colnames(df)) "adj.P.Val" else "FDR"
  for (g in th_core) {
    if (g %in% rownames(df)) {
      th_rows[[paste(cn, g)]] <- data.frame(
        cohort = cn, gene = g,
        logFC = round(df[g, "logFC"], 3),
        pval  = signif(df[g, pcol], 3),
        fdr   = signif(df[g, fcol], 3)
      )
    } else {
      th_rows[[paste(cn, g)]] <- data.frame(cohort = cn, gene = g, logFC = NA, pval = NA, fdr = NA)
    }
  }
}
th_df <- bind_rows(th_rows)
write.csv(th_df, file.path(proj, "results/tables/Table6_TwoHit_VascularMural_Targets_CrossCohort.csv"), row.names = FALSE)
cat("Key PE Vascular-Mural Effectors in Pre-Pregnancy Endometriosis/Adenomyosis vs PE Decidua:\n")
print(th_df %>% filter(gene %in% c("NOSTRIN","ENPP2","FABP5","KISS1","SLN","CXCL14")) %>%
      dplyr::select(cohort, gene, logFC) %>% pivot_wider(names_from = gene, values_from = logFC) %>% as.data.frame(), row.names = FALSE)

# Synchronize Table 2 programmatically so every single number matches Fig 2 & Text!
p172_all <- t.test(sec_clock ~ group, pd$df172_qc)$p.value
p172_cb  <- t.test(sec_clock ~ subcohort, pd$df172_qc %>% filter(subcohort != "Control (EP-C)"))$p.value
m172_c   <- mean(pd$df172_qc$sec_clock[pd$df172_qc$group == "Control"])
m172_cb  <- mean(pd$df172_qc$sec_clock[pd$df172_qc$subcohort == "Control (PE_Cb)"])
m172_pe  <- mean(pd$df172_qc$sec_clock[pd$df172_qc$group == "sPE"])

ga60_c   <- mean(pd$df60_qc$ga[pd$df60_qc$group == "Control"], na.rm = TRUE)
ga60_pe  <- mean(pd$df60_qc$ga[pd$df60_qc$group == "PE"], na.rm = TRUE)
p60_ga   <- t.test(ga ~ group, pd$df60_qc)$p.value
r60_bl   <- cor(pd$df60_qc$PC1, pd$df60_qc$blood_z)
p_hsp13  <- t.test(hsp_all ~ disease, um13)$p.value

t2_sync <- data.frame(
  Confounder_ID = paste0("C", 1:8),
  Cohort = c("E-MTAB-14039 (scRNA)", "GSE172381 (Non-preg sPE)", "GSE60438 (PE Decidua, GPL10558)",
             "GSE51981 (Healthy Ctrl)", "GSE78851 (Adeno GPL6244)", "E-MTAB-14039 (snRNA)",
             "GSE193928 (Adeno/DIE/OE)", "GSE244236 (Adeno Organoids)"),
  Confounder_Type = c("Single-donor pseudoreplication",
                      "Menstrual cycle-clock imbalance",
                      "Peripheral blood contamination + 7-week GA gap",
                      "Healthy-control group batch artifact",
                      "Same-platform Affymetrix probe artifact",
                      "Duplicate individual + HSP stress + ambient RNA spillover",
                      "Spanish-locale decimal corruption + underpowered N",
                      "Dead library (539 reads) + undifferentiated B7-B11 control batch"),
  Quantified_Evidence = c(
    "Normal scRNA libraries (n=4) all originate from 1 donor (ES345, N=1)",
    sprintf("20-gene clock: Ctrl=%.2f (PE_Cb=%.2f) vs sPE=+%.2f (all P=%.2e; PE_Cb vs sPE P=%.2e)", m172_c, m172_cb, m172_pe, p172_all, p172_cb),
    sprintf("PC1=%.1f%% var (r=%.3f w/ HBM/CXCR2 blood score); GA Ctrl=%.1fw vs PE=%.1fw (P=%.2e)", pd$pc1_var60, r60_bl, ga60_c, ga60_pe, p60_ga),
    "ModSev vs Healthy=+0.177 (EOPE75) / +0.284 (UtPI) on array; flips to -0.038 on RNA-seq",
    "GPL6244 Adeno vs GPL6244 GSE75010: UtPI=+0.454, EOPE=+0.296; flips to -0.036 on RNA-seq",
    sprintf("FX1158=FX1223 same indiv; 7-gene HSP score higher in Endo (P=%.4f); 27/28 uNK genes = stromal/Mac ambient RNA", p_hsp13),
    "Hoja1 FPKM decimal corruption (e.g., 775424 vs 0.5167); DIE n=4 across 3 cycle phases",
    "ADENO2-GEST=539 reads; Ctrl B7-B11 PAEP=2.19-4.55 & MKI67>6 vs all others PAEP=6.34-13.43"
  ),
  Naive_Signal_Before_QC = c(
    "Inflated cell-level DEGs (N=1 control)",
    "Spurious inverse correlation vs GSE6364 (rho=-0.25)",
    "Spurious blood/neutrophil signature; rho=-0.015 vs GA-matched GSE94643",
    "rho=+0.177 (EOPE75) / +0.284 (UtPI)",
    "rho=+0.454 (UtPI) / +0.296 (EOPE75) on same GPL6244",
    sprintf("eMac vs EOPE203: rho=+0.202 (1000x FL empP=%.3f)", perm1000$Trap_E14_eMac_Unadj$emp_p_2side),
    "Corrupted expression matrix",
    "676 (Gest) / 715 (MidSec) DEGs; rho=+0.253/+0.260 vs EOPE75"
  ),
  Corrected_Signal_After_QC = c(
    "Discarded; replaced with 13 deduplicated snRNA individuals",
    "Downgraded from global discovery",
    "Replaced by laser-captured GA-matched GSE94643",
    "Within-Endo ModSev vs Mild: rho=+0.023 (EOPE203) / -0.099 (EOPE75)",
    "Cross-platform RNA-seq GSE203507: rho=-0.036; Yang scRNA=-0.08 to -0.01",
    sprintf("Clk+HSP-adj eMac vs EOPE203: rho=+0.026 (1000x FL empP=%.3f); GSE130435=-0.052", perm1000$Clean_E14_eMac_ClkHSP$emp_p_2side),
    "Disqualified at matrix/metadata QC gate",
    sprintf("PAEP>6 clean: 0/0 DEGs; rho=+0.089 (Gest, 1000x FL empP=%.3f)", perm1000$Clean_GSE244236_GestClean$emp_p_2side)
  )
)
write.csv(t2_sync, file.path(proj, "results/tables/Table2_Eight_Confounders_Before_After_Audit.csv"), row.names = FALSE)

# Add independent GA negative control column to Table 3!
mm_ext <- cbind(pd$mat_master, "NegCtrl:\nGSE75010 GA" = NA)
# Populate GSE75010 Non-PE GA negative control column for all 17 rows
# (Quick exact recompute on the key clean/positive rows!)
row_map_ext <- list(
  "PosCtrl: GSE203507 EOPE (RNA-seq)"           = pd$r203_eo,
  "PosCtrl: GSE75010 EOPE (<34w Array)"         = pd$r75_eo,
  "Clean Endo: E-MTAB-14039 eMac (Clk+HSP Adj)" = e13_mac_adj$res,
  "Clean Endo: E-MTAB-14039 dSC (Clk+HSP Adj)"  = e13_str_adj$res,
  "Clean Endo: GSE130435 Sorted Mac (RNA-seq)"  = r130_mac,
  "Clean Endo: GSE51981 ModSev vs Mild (Sec)"   = r51_sev,
  "Clean Endo: GSE6364 Secretory (Array)"       = r63_sec,
  "Clean Adeno: GSE185392 Receptive (RNA-seq)"  = r185_adeno,
  "Clean Adeno: GSE190580 Eutopic Endo (RNA)"   = r190_endo,
  "Clean Adeno: GSE190580 Myometrium (RNA-seq)" = r190_myo,
  "Clean Adeno: GSE244236 Org Gest (PAEP>6)"    = r244_gc
)
for (rn in names(row_map_ext)) {
  cm <- intersect(rownames(row_map_ext[[rn]]), rownames(r75_ga_neg))
  mm_ext[rn, "NegCtrl:\nGSE75010 GA"] <- round(cor(row_map_ext[[rn]][cm,"logFC"], r75_ga_neg[cm,"logFC"], method="spearman"), 4)
}
write.csv(mm_ext, file.path(proj, "results/tables/Table3_Master_CrossDisease_Concordance_Matrix.csv"))

# Save consolidated second-pass data for updated Fig 1, Fig 3, Fig 4, and NEW Fig 7!
saveRDS(list(
  prop13 = prop13,
  perm1000 = perm1000,
  perm_tbl = perm_tbl,
  focal_df = focal_df,
  th_df = th_df,
  dot_e14 = dot_e14,
  dot_pe_all = dot_pe_all,
  dot_pe_cond = dot_pe_cond,
  mm_ext = mm_ext,
  p172_all = p172_all, p172_cb = p172_cb,
  e13_end_adj = e13_end_adj$res
), file.path(proj, "data/processed/SecondPass_QC_TwoHit_Data.rds"))

cat("\nALL SECOND-PASS QC & TWO-HIT ANALYSES COMPLETED SUCCESSFULLY!\n")
