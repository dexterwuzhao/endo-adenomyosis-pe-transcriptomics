# 02b_head_to_head_endo_vs_adeno_pe.R
# Purpose: Head-to-head comparison of Endometriosis (GSE6364) vs Adenomyosis (GSE78851) eutopic endometrium
#          against PE maternal decidua single-cell lineages (Yang 2023), GA-matched decidua (GSE94643),
#          GA-matched EOPE RNA-seq (GSE203507), and EOPE + Uterine Artery PI (GSE75010).
# Uses offline org.Hs.eg.db GO/KEGG pathways + gene-level concordance (zero external web dependencies).

set.seed(20261211)
suppressPackageStartupMessages({
  library(GEOquery); library(SummarizedExperiment); library(limma); library(edgeR)
  library(AnnotationDbi); library(hugene10sttranscriptcluster.db); library(hugene20sttranscriptcluster.db)
  library(hgu133plus2.db); library(clusterProfiler); library(org.Hs.eg.db); library(dplyr)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
collapse_probes <- function(expr_mat, db_pkg) {
  syms <- suppressMessages(mapIds(db_pkg, keys = rownames(expr_mat), column = "SYMBOL", keytype = "PROBEID", multiVals = "first"))
  keep <- !is.na(syms) & syms != ""
  mat <- expr_mat[keep, , drop = FALSE]; s <- syms[keep]
  ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
  mat <- mat[ord, , drop = FALSE]; s <- s[ord]
  mat <- mat[!duplicated(s), , drop = FALSE]; rownames(mat) <- s[!duplicated(s)]
  mat
}

# 1. Load & filter GSE78851 (Adenomyosis eutopic endometrium - Fresh Tissue Samples only!)
g78 <- getGEO(filename = file.path(proj, "data/raw/GSE78851/GSE78851_series_matrix.txt.gz"), getGPL = FALSE)
pd78 <- as.data.frame(colData(g78))
e78 <- collapse_probes(assay(g78), hugene10sttranscriptcluster.db)

# Inspect exact sample groups (Fresh tissue vs cultured cells if present!)
all_ch78 <- apply(pd78[, grep("^characteristics_ch1", colnames(pd78)), drop=FALSE], 1, paste, collapse="; ")
pd78$is_fresh <- grepl("Fresh Tissue", all_ch78, ignore.case = TRUE)
pd78$adeno <- factor(ifelse(grepl("No Adenomyosis", all_ch78, ignore.case = TRUE), "Ctrl", "Adeno"), levels = c("Ctrl", "Adeno"))
cat("=== GSE78851 Breakdown ===\n")
print(table(pd78$is_fresh, pd78$adeno))

# Analyze Fresh Tissue AND (if cultured decidualized eSF exist!) Cultured eSF separately!
run_adeno_de <- function(idx, label) {
  sub_pd <- pd78[idx, ]
  res <- topTable(eBayes(lmFit(e78[, idx], model.matrix(~ adeno, sub_pd))), coef = "adenoAdeno", number = Inf)
  cat(sprintf("GSE78851 [%s] (Ctrl=%d, Adeno=%d): FDR<0.05=%d | FDR<0.10=%d | P<0.05=%d\n",
              label, sum(sub_pd$adeno=="Ctrl"), sum(sub_pd$adeno=="Adeno"),
              sum(res$adj.P.Val<0.05), sum(res$adj.P.Val<0.10), sum(res$P.Value<0.05)))
  res
}

res78_fresh <- if (sum(pd78$is_fresh) >= 6) run_adeno_de(pd78$is_fresh, "Fresh_Tissue") else NULL
res78_cult  <- if (sum(!pd78$is_fresh) >= 6) run_adeno_de(!pd78$is_fresh, "Cultured_eSF") else NULL

# 2. Load PE cohorts
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_by_lineage.rds"))
d75 <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
k_eo <- d75$pheno$ga < 34 & !is.na(d75$pheno$ga)
r75_eo <- topTable(eBayes(lmFit(d75$expr[, k_eo], model.matrix(~ ga + diag, d75$pheno[k_eo,]))), coef="diagPE", number=Inf)

# Also compute gene correlations with Uterine Artery Pulsatility Index (ut_pi) in GSE75010 (N=52)!
k_pi <- !is.na(d75$pheno$ut_pi)
r75_pi <- topTable(eBayes(lmFit(d75$expr[, k_pi], model.matrix(~ ut_pi, d75$pheno[k_pi,]))), coef="ut_pi", number=Inf)
cat(sprintf("\nGSE75010 Uterine Artery PI association (N=%d): FDR<0.05=%d | P<0.01=%d\n",
            sum(k_pi), sum(r75_pi$adj.P.Val<0.05), sum(r75_pi$P.Value<0.01)))

d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
s203 <- d203$pheno$clinical.group.ch1 %in% c("EOPE","EOPE+FGR","iPTB")
p203 <- d203$pheno[s203, ]; p203$grp <- factor(ifelse(p203$clinical.group.ch1=="iPTB","iPTB","EOPE"), levels=c("iPTB","EOPE"))
p203$sex <- factor(p203[["assigned.neonatal_sex.ch1"]])
y203 <- normLibSizes(DGEList(counts=d203$counts[, s203])[filterByExpr(DGEList(counts=d203$counts[, s203]), group=p203$grp), , keep.lib.sizes=FALSE])
r203 <- topTags(glmQLFTest(glmQLFit(estimateDisp(y203, model.matrix(~ ga + sex + grp, p203)), model.matrix(~ ga + sex + grp, p203)), coef="grpEOPE"), n=Inf)$table

g94 <- getGEO(filename = file.path(proj, "data/raw/GSE94643/GSE94643_series_matrix.txt.gz"), getGPL = FALSE)
pd94 <- as.data.frame(colData(g94))
pd94$region <- ifelse(grepl("basalis", pd94$title, ignore.case=TRUE), "Basalis", "Parietalis")
pd94$group <- factor(ifelse(grepl("preeclampsia", pd94$title, ignore.case=TRUE), "sPE", "Ctrl"), levels=c("Ctrl","sPE"))
e94 <- collapse_probes(assay(g94), hugene20sttranscriptcluster.db)
r94_bas <- topTable(eBayes(lmFit(e94[, pd94$region=="Basalis"], model.matrix(~ group, pd94[pd94$region=="Basalis",]))), coef="groupsPE", number=Inf)
r94_par <- topTable(eBayes(lmFit(e94[, pd94$region=="Parietalis"], model.matrix(~ group, pd94[pd94$region=="Parietalis",]))), coef="groupsPE", number=Inf)

# 3. Compare Adenomyosis (Fresh & Cultured eSF) against ALL PE targets!
pe_targets <- c(
  list(GSE94643_Bas=r94_bas, GSE94643_Par=r94_par, GSE203507_EOPE=r203, GSE75010_EOPE=r75_eo, GSE75010_UtPI=r75_pi),
  setNames(pb_pe, paste0("YangSC_", names(pb_pe)))
)

for (anm in c("Fresh_Tissue", "Cultured_eSF")) {
  ar <- if (anm == "Fresh_Tissue") res78_fresh else res78_cult
  if (is.null(ar)) next
  cat(sprintf("\n=== Adenomyosis (%s) vs ALL PE Targets ===\n", anm))
  for (tnm in names(pe_targets)) {
    tr <- pe_targets[[tnm]]
    cm <- intersect(rownames(ar), rownames(tr))
    ct <- suppressWarnings(cor.test(ar[cm,"logFC"], tr[cm,"logFC"], method="spearman"))
    cat(sprintf("  vs %-22s (n=%5d): rho = %+.4f, p = %.3g\n", tnm, length(cm), ct$estimate, ct$p.value))
  }
}
