# 04c_pe_decidua_crosscheck_with_bulk.R
# Purpose: Test cell-type-specific concordance between Yang 2023 PE decidua donor-level pseudobulk DE
#          (8 maternal lineages) and:
#          (A) Independent PE cohorts (positive controls: GSE94643 GA-matched decidua, GSE203507 EOPE vs iPTB, GSE75010 EOPE)
#          (B) Endometriosis secretory eutopic endometrium (GSE6364 clock-adj & phase-adj)
#          Also test whether Yang 2023 maternal cell-type markers / PE signatures correlate with Uterine Artery PI in GSE75010!

set.seed(20261211)
suppressPackageStartupMessages({
  library(GEOquery); library(SummarizedExperiment); library(limma); library(edgeR)
  library(fgsea); library(dplyr); library(AnnotationDbi)
  library(hgu133plus2.db); library(hugene20sttranscriptcluster.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_by_lineage.rds"))

collapse_probes <- function(expr_mat, db_pkg) {
  syms <- suppressMessages(mapIds(db_pkg, keys = rownames(expr_mat), column = "SYMBOL", keytype = "PROBEID", multiVals = "first"))
  keep <- !is.na(syms) & syms != ""
  mat <- expr_mat[keep, , drop = FALSE]; s <- syms[keep]
  ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]; s <- s[ord]
  mat <- mat[!duplicated(s), , drop = FALSE]; rownames(mat) <- s[!duplicated(s)]
  mat
}

# Load GSE6364 Endo Secretory (phase-adj & clock-adj)
g63 <- getGEO(filename = file.path(proj, "data/raw/GSE6364/GSE6364_series_matrix.txt.gz"), getGPL = FALSE)
pd63 <- as.data.frame(colData(g63))
e63 <- collapse_probes(log2(pmax(assay(g63), 0) + 1), hgu133plus2.db)
pd63$disease <- factor(ifelse(grepl("Endometriosis", pd63$characteristics_ch1), "Endo", "Normal"), levels = c("Normal", "Endo"))
pd63$phase <- ifelse(grepl("Proliferative", pd63$characteristics_ch1), "Prolif", ifelse(grepl("Early", pd63$characteristics_ch1), "EarlySec", "MidSec"))
i63 <- pd63$phase %in% c("EarlySec", "MidSec")
norm_idx <- pd63$disease == "Normal" & pd63$phase %in% c("Prolif", "MidSec")
r_clk <- topTable(eBayes(lmFit(e63[, norm_idx], model.matrix(~ factor(phase, levels=c("Prolif","MidSec")), pd63[norm_idx,]))), coef=2, number=Inf)
cu <- head(rownames(r_clk)[r_clk$logFC > 2], 50); cd <- head(rownames(r_clk)[r_clk$logFC < -2], 50)
pd63$cycle_clock <- colMeans(t(scale(t(e63[cu,])))) - colMeans(t(scale(t(e63[cd,]))))
r63_sec <- topTable(eBayes(lmFit(e63[, i63], model.matrix(~ phase + disease, pd63[i63,]))), coef = "diseaseEndo", number = Inf)
r63_clk <- topTable(eBayes(lmFit(e63[, i63], model.matrix(~ phase + cycle_clock + disease, pd63[i63,]))), coef = "diseaseEndo", number = Inf)

# Load GSE94643 (GA-matched sPE decidua)
g94 <- getGEO(filename = file.path(proj, "data/raw/GSE94643/GSE94643_series_matrix.txt.gz"), getGPL = FALSE)
pd94 <- as.data.frame(colData(g94))
pd94$region <- ifelse(grepl("basalis", pd94$title, ignore.case=TRUE), "Basalis", "Parietalis")
pd94$group <- factor(ifelse(grepl("preeclampsia", pd94$title, ignore.case=TRUE), "sPE", "Ctrl"), levels=c("Ctrl","sPE"))
e94 <- collapse_probes(assay(g94), hugene20sttranscriptcluster.db)
r94_bas <- topTable(eBayes(lmFit(e94[, pd94$region=="Basalis"], model.matrix(~ group, pd94[pd94$region=="Basalis",]))), coef="groupsPE", number=Inf)
r94_par <- topTable(eBayes(lmFit(e94[, pd94$region=="Parietalis"], model.matrix(~ group, pd94[pd94$region=="Parietalis",]))), coef="groupsPE", number=Inf)

# Load GSE75010 EOPE vs Preterm<34w & GSE203507 EOPE vs iPTB
d75 <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
k_eo <- d75$pheno$ga < 34 & !is.na(d75$pheno$ga)
r75_eo <- topTable(eBayes(lmFit(d75$expr[, k_eo], model.matrix(~ ga + diag, d75$pheno[k_eo,]))), coef="diagPE", number=Inf)

d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
s203 <- d203$pheno$clinical.group.ch1 %in% c("EOPE","EOPE+FGR","iPTB")
p203 <- d203$pheno[s203, ]; p203$grp <- factor(ifelse(p203$clinical.group.ch1=="iPTB","iPTB","EOPE"), levels=c("iPTB","EOPE"))
p203$sex <- factor(p203[["assigned.neonatal_sex.ch1"]])
y203 <- normLibSizes(DGEList(counts=d203$counts[, s203])[filterByExpr(DGEList(counts=d203$counts[, s203]), group=p203$grp), , keep.lib.sizes=FALSE])
r203 <- topTags(glmQLFTest(glmQLFit(estimateDisp(y203, model.matrix(~ ga + sex + grp, p203)), model.matrix(~ ga + sex + grp, p203)), coef="grpEOPE"), n=Inf)$table

# Compare each PE decidua maternal cell lineage against PE bulk controls + GSE6364 Endo Secretory!
rows <- list()
for (lin in names(pb_pe)) {
  pr <- pb_pe[[lin]]
  test_one <- function(ref_df, col = "logFC") {
    cm <- intersect(rownames(pr), rownames(ref_df))
    ct <- suppressWarnings(cor.test(pr[cm, "logFC"], ref_df[cm, col], method = "spearman"))
    c(rho = unname(ct$estimate), p = ct$p.value, n = length(cm))
  }
  c94b <- test_one(r94_bas); c94p <- test_one(r94_par)
  c75  <- test_one(r75_eo);  c203 <- test_one(r203)
  c63s <- test_one(r63_sec); c63c <- test_one(r63_clk)

  rows[[lin]] <- data.frame(
    lineage = lin, n_genes = nrow(pr),
    rho_GSE94643_Bas = round(c94b["rho"], 4), p_94b = signif(c94b["p"], 2),
    rho_GSE94643_Par = round(c94p["rho"], 4), p_94p = signif(c94p["p"], 2),
    rho_GSE75010_EOPE = round(c75["rho"], 4), p_75 = signif(c75["p"], 2),
    rho_GSE203507_EOPE = round(c203["rho"], 4), p_203 = signif(c203["p"], 2),
    rho_Endo6364_Sec = round(c63s["rho"], 4), p_63s = signif(c63s["p"], 2),
    rho_Endo6364_Clk = round(c63c["rho"], 4), p_63c = signif(c63c["p"], 2)
  )
}
res_df <- bind_rows(rows)
write.csv(res_df, file.path(proj, "results/tables/Yang2023_lineage_cross_cohort_concordance.csv"), row.names = FALSE)
cat("=== Cell-Type-Specific Cross-Cohort Concordance (Yang 2023 Maternal Decidua Pseudobulk vs PE & Endo Cohorts) ===\n")
print(res_df, row.names = FALSE)
