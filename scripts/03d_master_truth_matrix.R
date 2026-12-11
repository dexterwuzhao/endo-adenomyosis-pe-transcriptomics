# 03d_master_truth_matrix.R
# Purpose: Brutally honest Master Cross-Cohort Truth Matrix across ALL clean cohorts
#          to answer TWO decisive questions:
#   Q1: Why did E-MTAB-14039 Endo have higher HSP/Hypoxia AND negative rho with GSE51981/GSE6364?
#       (Check donor menstrual-cycle clock PAEP/GPX3/DPP4/FOXO1/IGFBP1/ESR1/PGR & HSP across all lineages!)
#   Q2: Across ALL confounder-free Endometriosis contrasts (E-MTAB-14039 raw & clock/HSP-adj, GSE51981 ModSev vs Mild,
#       GSE51981 Endo vs UterinePath, GSE6364 Sec) vs ALL confounder-free PE contrasts (GSE203507 EOPE vs iPTB,
#       GSE75010 EOPE, GSE75010 UtPI, GSE94643 GA-matched Basalis, Yang2023 PE decidua),
#       is there ANY genuine, reproducible shared transcriptomic / pathway axis — OR is the true answer
#       that eutopic endometriosis endometrium and PE placenta/decidua share NO strong global program (honest null/focal result)?

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat); library(edgeR); library(limma); library(Matrix)
  library(GEOquery); library(hgu133plus2.db); library(hugene10sttranscriptcluster.db); library(hugene20sttranscriptcluster.db); library(AnnotationDbi)
  library(fgsea); library(clusterProfiler); library(org.Hs.eg.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
seu  <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))
d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d75  <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
d51  <- readRDS(file.path(proj, "data/processed/GSE51981_clean.rds"))
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_clean_noHB.rds"))
sdrf <- read.delim(file.path(proj, "data/raw/E-MTAB-14039.sdrf.txt"), check.names = FALSE)
mf   <- read.csv(file.path(proj, "data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"))
sdrf_u <- sdrf[!duplicated(sdrf[["Source Name"]]), ]

# 1. Compute WHOLE-BIOPSY (pseudobulk all cells) cycle-clock & HSP score for the 13 unique individuals in E-MTAB-14039!
md <- seu@meta.data
counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")
m_idx <- match(md$donor_id, mf$donor_id)
md$true_indiv <- sdrf_u[["Characteristics[individual]"]][match(mf$sample_id[m_idx], sdrf_u[["Source Name"]])]

uids <- sort(unique(md$true_indiv))
pb_all <- sapply(uids, function(u) Matrix::rowSums(counts_mat[, rownames(md)[md$true_indiv == u], drop = FALSE]))
pb_all <- pb_all[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(pb_all)), ]
lc_all <- cpm(normLibSizes(DGEList(counts = pb_all)), log = TRUE, prior.count = 2)

um <- md[match(uids, md$true_indiv), c("true_indiv","disease","cycle_stage_fine")]
rownames(um) <- um$true_indiv
um$disease <- factor(um$disease, levels = c("Normal","Endo"))

# Endometrial secretory clock: LATE/MID-SECRETORY markers (+) minus PROLIF/EARLY markers (-)
sec_pos <- intersect(c("PAEP","GPX3","DPP4","MAOA","S100P","CLDN4","SPP1","DKK1","FOXO1","SCARA5","LEFTY2","IGFBP1"), rownames(lc_all))
sec_neg <- intersect(c("ESR1","PGR","MKI67","TOP2A","SFRP4","MMP11","IHH","MSX1"), rownames(lc_all))
hsp_g   <- intersect(c("HSPA1A","HSPA1B","HSP90AA1","HSP90AB1","HSPA8","DNAJB1","HSPH1"), rownames(lc_all))
hyp_g   <- intersect(c("LDHA","SLC16A3","NDRG1","HILPDA","ANKRD37","BNIP3","VEGFA","PGK1","EGLN3"), rownames(lc_all))

zrow <- function(m) t(scale(t(m)))
um$sec_clock <- round(colMeans(zrow(lc_all[sec_pos, ])) - colMeans(zrow(lc_all[sec_neg, ])), 3)
um$hsp_all   <- round(colMeans(zrow(lc_all[hsp_g, ])), 3)
um$hyp_all   <- round(colMeans(zrow(lc_all[hyp_g, ])), 3)
um$frac_gland <- round(sapply(uids, function(u) mean(md$lineage[md$true_indiv == u] == "Glandular_Epi")), 3)
um$frac_predec <- round(sapply(uids, function(u) mean(md$lineage[md$true_indiv == u] == "Stromal_PreDecid")), 3)

cat("=== Q1: E-MTAB-14039 (13 UNIQUE INDIVIDUALS) WHOLE-BIOPSY CYCLE CLOCK & HSP AUDIT ===\n")
print(um[order(um$disease, um$sec_clock), ], row.names = FALSE)
cat(sprintf("Sec_clock Endo vs Normal: mean Norm=%.2f vs Endo=%.2f | t-test p=%.4f\n",
    mean(um$sec_clock[um$disease=="Normal"]), mean(um$sec_clock[um$disease=="Endo"]), t.test(sec_clock ~ disease, um)$p.value))
cat(sprintf("HSP_all   Endo vs Normal: mean Norm=%.2f vs Endo=%.2f | t-test p=%.4f\n",
    mean(um$hsp_all[um$disease=="Normal"]), mean(um$hsp_all[um$disease=="Endo"]), t.test(hsp_all ~ disease, um)$p.value))
cat(sprintf("Hyp_all   Endo vs Normal: mean Norm=%.2f vs Endo=%.2f | t-test p=%.4f\n",
    mean(um$hyp_all[um$disease=="Normal"]), mean(um$hyp_all[um$disease=="Endo"]), t.test(hyp_all ~ disease, um)$p.value))
cat(sprintf("Cor(sec_clock, hsp_all) = %.3f | Cor(sec_clock, hyp_all) = %.3f | Cor(hsp_all, hyp_all) = %.3f\n",
    cor(um$sec_clock, um$hsp_all), cor(um$sec_clock, um$hyp_all), cor(um$hsp_all, um$hyp_all)))

# 2. Compute clean DE vectors for ALL cohorts!
# (a) E-MTAB-14039 whole-biopsy & Macrophage (raw cycle_f vs cycle_clock-adj vs cycle_clock+hsp-adj)
run_pb <- function(lin_name, formula_str) {
  idx <- if (lin_name == "All") seq_len(nrow(md)) else which(md$lineage == lin_name)
  smd <- md[idx, ]
  mat <- sapply(uids, function(u) Matrix::rowSums(counts_mat[, rownames(smd)[smd$true_indiv == u], drop = FALSE]))
  mat <- mat[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(mat)), ]
  y <- DGEList(counts = mat, group = um$disease)
  y <- y[filterByExpr(y, group = um$disease, min.count = 5), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- model.matrix(as.formula(formula_str), um)
  topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "diseaseEndo"), n = Inf)$table
}
e_mac_raw   <- run_pb("Macrophage", "~ cycle_stage_fine + disease")
e_mac_clk   <- run_pb("Macrophage", "~ sec_clock + disease")
e_mac_clkhsp <- run_pb("Macrophage", "~ sec_clock + hsp_all + disease")
e_str_clk   <- run_pb("Stromal_Decid", "~ sec_clock + disease")
e_all_clk   <- run_pb("All", "~ sec_clock + disease")

# (b) GSE51981: ModSev vs Mild (secretory) & Endo vs UterinePath (secretory)
k51 <- d51$pheno$severity %in% c("Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51 <- d51$pheno[k51, ]; p51$sev <- factor(p51$severity, levels=c("Minimal/Mild","Moderate/Severe"))
r51_sev <- topTable(eBayes(lmFit(d51$expr[, k51], model.matrix(~ factor(phase) + sev, p51))), coef="sevModerate/Severe", number=Inf)

k51u <- d51$pheno$severity %in% c("Uterine Pelvic Pathology", "Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51u <- d51$pheno[k51u, ]; p51u$grp <- factor(ifelse(p51u$severity=="Uterine Pelvic Pathology","UP","Endo"), levels=c("UP","Endo"))
r51_up <- topTable(eBayes(lmFit(d51$expr[, k51u], model.matrix(~ factor(phase) + grp, p51u))), coef="grpEndo", number=Inf)

# (c) GSE6364: Secretory Endo vs Normal (UCSF)
g63 <- getGEO(filename = file.path(proj, "data/raw/GSE6364/GSE6364_series_matrix.txt.gz"), getGPL = FALSE)
ex63 <- SummarizedExperiment::assay(g63); ph63 <- as.data.frame(SummarizedExperiment::colData(g63))
sym63 <- mapIds(hgu133plus2.db, keys = rownames(ex63), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok63 <- !is.na(sym63); ex63 <- ex63[ok63, ]; sym63 <- sym63[ok63]
ord63 <- order(rowMeans(ex63), decreasing = TRUE); ex63 <- ex63[ord63, ]; sym63 <- sym63[ord63]
kdup <- !duplicated(sym63); ex63 <- log2(pmax(ex63[kdup, ], 1)); rownames(ex63) <- sym63[kdup]
txt63 <- apply(ph63[, intersect(c("title","source_name_ch1","characteristics_ch1","characteristics_ch1.1","description"), colnames(ph63)), drop=FALSE], 1, paste, collapse=" ")
dis63 <- ifelse(grepl("Endometriosis", txt63, ignore.case = TRUE), "Endo", "Normal")
cyc63 <- ifelse(grepl("Mid", txt63, ignore.case = TRUE), "MidSec", ifelse(grepl("Early", txt63, ignore.case = TRUE), "EarlySec", "Prolif"))
k63 <- cyc63 %in% c("EarlySec", "MidSec")
r63_sec <- topTable(eBayes(lmFit(ex63[, k63], model.matrix(~ factor(cyc63[k63]) + factor(dis63[k63], levels=c("Normal","Endo"))))), coef=3, number=Inf)

# (d) GSE203507 EOPE vs iPTB (GA+sex adj) & FGR vs iPTB
run_203 <- function(case_grp) {
  s <- d203$pheno$clinical.group.ch1 %in% c(case_grp, "iPTB")
  p <- d203$pheno[s, ]; p$grp <- factor(ifelse(p$clinical.group.ch1=="iPTB","Ctrl","Case"), levels=c("Ctrl","Case"))
  p$sex <- factor(p[["assigned.neonatal_sex.ch1"]])
  y <- normLibSizes(DGEList(counts=d203$counts[, s])[filterByExpr(DGEList(counts=d203$counts[, s]), group=p$grp), , keep.lib.sizes=FALSE])
  des <- model.matrix(~ ga + sex + grp, p)
  topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef="grpCase"), n=Inf)$table
}
r203_eo  <- run_203(c("EOPE","EOPE+FGR"))
r203_fgr <- run_203("FGR")

# (e) GSE75010 EOPE (<34w), LOPE (>=34w), UtPI
k_eo <- d75$pheno$ga < 34 & !is.na(d75$pheno$ga)
k_lo <- d75$pheno$ga >= 34 & !is.na(d75$pheno$ga)
k_pi <- !is.na(d75$pheno$ut_pi)
r75_eo <- topTable(eBayes(lmFit(d75$expr[, k_eo], model.matrix(~ ga + diag, d75$pheno[k_eo,]))), coef="diagPE", number=Inf)
r75_lo <- topTable(eBayes(lmFit(d75$expr[, k_lo], model.matrix(~ ga + diag, d75$pheno[k_lo,]))), coef="diagPE", number=Inf)
r75_pi <- topTable(eBayes(lmFit(d75$expr[, k_pi], model.matrix(~ ut_pi, d75$pheno[k_pi,]))), coef="ut_pi", number=Inf)

# (f) GSE94643 GA-matched sPE Decidua Basalis (N=8: 4 sPE vs 4 preterm Ctrl!)
g94 <- getGEO(filename = file.path(proj, "data/raw/GSE94643/GSE94643_series_matrix.txt.gz"), getGPL = FALSE)
ex94 <- SummarizedExperiment::assay(g94); ph94 <- as.data.frame(SummarizedExperiment::colData(g94))
# Check GSE94643 platform / IDs!
cat("\n=== GSE94643 info ===\n")
cat("Platform:", unique(ph94$platform_id), "| Dim:", nrow(ex94), "x", ncol(ex94), "| head rownames:", paste(head(rownames(ex94), 5), collapse=","), "\n")
txt94 <- apply(ph94[, intersect(c("title","source_name_ch1","characteristics_ch1","characteristics_ch1.1","characteristics_ch1.2"), colnames(ph94)), drop=FALSE], 1, paste, collapse=" ")
is_bas <- grepl("basalis", txt94, ignore.case = TRUE)
is_pe  <- grepl("sPE|preeclamp|severe", txt94, ignore.case = TRUE) & !grepl("control|preterm|nPTB|PTB", txt94, ignore.case = TRUE)
cat("GSE94643 basalis x PE table:\n"); print(table(is_bas, is_pe))
if (unique(ph94$platform_id)[1] == "GPL6244" || unique(ph94$platform_id)[1] == "GPL16686") {
  db94 <- if (unique(ph94$platform_id)[1] == "GPL6244") hugene10sttranscriptcluster.db else hugene20sttranscriptcluster.db
  sym94 <- mapIds(db94, keys = rownames(ex94), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
} else {
  sym94 <- rownames(ex94)
}
ok94 <- !is.na(sym94); ex94 <- ex94[ok94, ]; sym94 <- sym94[ok94]
ord94 <- order(rowMeans(ex94, na.rm=TRUE), decreasing=TRUE); ex94 <- ex94[ord94, ]; sym94 <- sym94[ord94]
kdup94 <- !duplicated(sym94); ex94 <- ex94[kdup94, ]; rownames(ex94) <- sym94[kdup94]
r94_bas <- topTable(eBayes(lmFit(ex94[, is_bas], model.matrix(~ factor(is_pe[is_bas])))), coef=2, number=Inf)

# 3. MASTER CROSS-COHORT SPEARMAN TRUTH MATRIX (Endo cohorts x PE cohorts!)
endo_list <- list(
  E14_Mac_raw   = e_mac_raw,
  E14_Mac_clk   = e_mac_clk,
  E14_Mac_clkHSP= e_mac_clkhsp,
  E14_Str_clk   = e_str_clk,
  E14_All_clk   = e_all_clk,
  G51_ModVsMild = r51_sev,
  G51_EndoVsUP  = r51_up,
  G63_SecEndo   = r63_sec
)
pe_list <- list(
  G203_EOPE  = r203_eo,
  G203_FGR   = r203_fgr,
  G75_EOPE   = r75_eo,
  G75_LOPE   = r75_lo,
  G75_UtPI   = r75_pi,
  G94_sPEbas = r94_bas,
  Yang_dMac  = pb_pe$dMac,
  Yang_dSC   = pb_pe$dSC,
  Yang_Endo  = pb_pe$Endothelial
)

mat_rho <- matrix(NA, nrow = length(endo_list), ncol = length(pe_list),
                  dimnames = list(names(endo_list), names(pe_list)))
for (en in names(endo_list)) {
  for (pn in names(pe_list)) {
    cm <- intersect(rownames(endo_list[[en]]), rownames(pe_list[[pn]]))
    if (length(cm) >= 500) {
      mat_rho[en, pn] <- round(cor(endo_list[[en]][cm, "logFC"], pe_list[[pn]][cm, "logFC"], method = "spearman"), 3)
    }
  }
}
cat("\n================================================================================\n")
cat("Q2: MASTER CROSS-COHORT SPEARMAN TRUTH MATRIX (Endometriosis Rows x PE Columns)\n")
cat("================================================================================\n")
print(mat_rho)
write.csv(mat_rho, file.path(proj, "results/tables/Master_CrossCohort_Truth_Matrix.csv"))

# Also check WITHIN-ENDOMETRIOSIS concordance (do the 3 Endo cohorts even agree with each other?!)
mat_ee <- matrix(NA, nrow = length(endo_list), ncol = length(endo_list),
                 dimnames = list(names(endo_list), names(endo_list)))
for (a in names(endo_list)) for (b in names(endo_list)) {
  cm <- intersect(rownames(endo_list[[a]]), rownames(endo_list[[b]]))
  mat_ee[a, b] <- round(cor(endo_list[[a]][cm,"logFC"], endo_list[[b]][cm,"logFC"], method="spearman"), 3)
}
cat("\n=== WITHIN-ENDOMETRIOSIS CONCORDANCE MATRIX ===\n")
print(mat_ee)

# Check HSP / FOS / JUN behavior in GSE203507 EOPE!
cat("\n=== CHECK HEAT-SHOCK & HYPOXIA GENES IN GSE203507 EOPE vs GSE75010 EOPE vs GSE94643 sPE ===\n")
g_st <- intersect(c("HSPA1A","HSPA1B","HSP90AA1","FOS","FOSB","JUN","JUNB","DUSP1","LDHA","SLC16A3","SDC4","CD63","FLT1","HILPDA","ANKRD37","TREM1","NDRG1","MIF","LEP","ENG","FSTL3"), rownames(r203_eo))
st_out <- data.frame(
  gene = g_st,
  EOPE203_lfc = round(r203_eo[g_st,"logFC"], 2),
  EOPE203_FDR = signif(r203_eo[g_st,"FDR"], 2),
  EOPE75_lfc  = round(r75_eo[g_st,"logFC"], 2),
  sPE94_lfc   = round(r94_bas[g_st,"logFC"], 2),
  Mac13_raw   = round(e_mac_raw[g_st,"logFC"], 2),
  Mac13_clk   = round(e_mac_clk[g_st,"logFC"], 2),
  G51_sev     = round(r51_sev[g_st,"logFC"], 2),
  G63_sec     = round(r63_sec[g_st,"logFC"], 2)
)
print(st_out, row.names = FALSE)
