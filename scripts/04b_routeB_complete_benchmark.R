# 04b_routeB_complete_benchmark.R
# Purpose: Definitive Route B QC & cross-platform PE benchmark for GSE244236 (Adenomyosis Organoids:
#          Mid-Secretory & Gestational phases, N=57) + consolidated Route B verdict table.

set.seed(20261211)
suppressPackageStartupMessages({
  library(readxl); library(GEOquery); library(edgeR); library(limma)
  library(org.Hs.eg.db); library(AnnotationDbi); library(hugene20sttranscriptcluster.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
rb   <- file.path(proj, "data/raw/RouteB")
d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d75  <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_clean_noHB.rds"))

run_203 <- function(case_grp, adj_ga = TRUE) {
  s <- d203$pheno$clinical.group.ch1 %in% c(case_grp, "iPTB")
  p <- d203$pheno[s, ]; p$grp <- factor(ifelse(p$clinical.group.ch1 == "iPTB", "Ctrl", "Case"), levels = c("Ctrl", "Case"))
  p$sex <- factor(p[["assigned.neonatal_sex.ch1"]])
  y <- normLibSizes(DGEList(counts = d203$counts[, s])[filterByExpr(DGEList(counts = d203$counts[, s]), group = p$grp), , keep.lib.sizes = FALSE])
  des <- if (adj_ga) model.matrix(~ ga + sex + grp, p) else model.matrix(~ sex + grp, p)
  topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "grpCase"), n = Inf)$table
}
r203_eo <- run_203(c("EOPE", "EOPE+FGR"), TRUE)
r203_tb <- run_203("TB", FALSE)
k_eo <- d75$pheno$ga < 34 & !is.na(d75$pheno$ga); k_pi <- !is.na(d75$pheno$ut_pi)
r75_eo <- topTable(eBayes(lmFit(d75$expr[, k_eo], model.matrix(~ ga + diag, d75$pheno[k_eo, ]))), coef = "diagPE", number = Inf)
r75_pi <- topTable(eBayes(lmFit(d75$expr[, k_pi], model.matrix(~ ut_pi, d75$pheno[k_pi, ]))), coef = "ut_pi", number = Inf)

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

# Load GSE244236
df <- as.data.frame(read_excel(file.path(rb, "GSE244236_Raw_Counts.xlsx"), sheet = 1))
se <- getGEO(filename = file.path(rb, "GSE244236_series_matrix.txt.gz"), getGPL = FALSE)
ph <- as.data.frame(SummarizedExperiment::colData(se))
ph$phase <- sub(".*: ", "", ph$characteristics_ch1.1)
ph$treat <- sub(".*: ", "", ph$characteristics_ch1.2)
ph$code  <- gsub(".*\\[|\\].*", "", ph$title)
ph$grp   <- ifelse(grepl("adenomyosis", ph$title, ignore.case = TRUE) | grepl("adenomyosis", ph$treat, ignore.case = TRUE), "Adeno", "Ctrl")
cat("=== GSE244236 Group x Phase ===\n")
print(table(ph$grp, ph$phase))
cat("Matched codes:", sum(ph$code %in% colnames(df)), "/", nrow(ph), "\n")
if (sum(ph$code %in% colnames(df)) < nrow(ph)) {
  cat("Unmatched:", setdiff(ph$code, colnames(df)), "\n")
}

sym <- mapIds(org.Hs.eg.db, keys = as.character(df[[1]]), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
ok <- !is.na(sym)
mat <- as.matrix(df[ok, -1]); storage.mode(mat) <- "numeric"
mat <- rowsum(mat, group = sym[ok])

keep_s <- ph$code %in% colnames(mat)
ph <- ph[keep_s, ]
mat <- mat[, ph$code]

run_sub <- function(mask, label) {
  sub <- mat[, mask]
  grp <- factor(ph$grp[mask], levels = c("Ctrl", "Adeno"))
  lc <- cpm(normLibSizes(DGEList(counts = sub)), log = TRUE, prior.count = 2)
  hsp_g <- intersect(c("HSPA1A","HSPA1B","HSP90AA1","HSP90AB1","HSPA8","DNAJB1","HSPH1"), rownames(lc))
  hsp <- colMeans(t(scale(t(lc[hsp_g, ]))))
  cat(sprintf("\n=== %s (N=%d Ctrl vs %d Adeno) | HSP p=%.4f ===\n", label, sum(grp == "Ctrl"), sum(grp == "Adeno"), t.test(hsp ~ grp)$p.value))
  y <- DGEList(counts = sub, group = grp)
  y <- y[filterByExpr(y, group = grp), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- model.matrix(~ grp)
  res <- topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "grpAdeno"), n = Inf)$table
  cat(sprintf("DE: tested=%d | FDR<0.05=%d | FDR<0.10=%d | P<0.01=%d\n",
      nrow(res), sum(res$FDR < 0.05), sum(res$FDR < 0.10), sum(res$PValue < 0.01)))
  if (sum(res$FDR < 0.05) > 0) print(head(res[, c("logFC","logCPM","PValue","FDR")], 10))

  c203 <- intersect(rownames(res), rownames(r203_eo))
  c75  <- intersect(rownames(res), rownames(r75_eo))
  c94  <- intersect(rownames(res), rownames(r94_bas))
  ctb  <- intersect(rownames(res), rownames(r203_tb))
  cy1  <- intersect(rownames(res), rownames(pb_pe$dSC))
  cy2  <- intersect(rownames(res), rownames(pb_pe$dMac))
  cy3  <- intersect(rownames(res), rownames(pb_pe$Endothelial))
  cy4  <- intersect(rownames(res), rownames(pb_pe$Glandular_Epi))
  cat(sprintf("BENCH %-24s | EOPE203=%+.3f | EOPE75=%+.3f | UtPI=%+.3f | sPE94=%+.3f | TB_ctrl=%+.3f | Y_dSC=%+.3f | Y_dMac=%+.3f | Y_Endo=%+.3f | Y_Gland=%+.3f\n",
      label,
      cor(res[c203,"logFC"], r203_eo[c203,"logFC"], method="spearman"),
      cor(res[c75,"logFC"],  r75_eo[c75,"logFC"],   method="spearman"),
      cor(res[c75,"logFC"],  r75_pi[c75,"logFC"],   method="spearman"),
      cor(res[c94,"logFC"],  r94_bas[c94,"logFC"],  method="spearman"),
      cor(res[ctb,"logFC"],  r203_tb[ctb,"logFC"],  method="spearman"),
      cor(res[cy1,"logFC"],  pb_pe$dSC[cy1,"logFC"], method="spearman"),
      cor(res[cy2,"logFC"],  pb_pe$dMac[cy2,"logFC"], method="spearman"),
      cor(res[cy3,"logFC"],  pb_pe$Endothelial[cy3,"logFC"], method="spearman"),
      cor(res[cy4,"logFC"],  pb_pe$Glandular_Epi[cy4,"logFC"], method="spearman")))
  invisible(res)
}

r_sec  <- run_sub(grepl("mid-secretory", ph$phase, ignore.case = TRUE), "GSE244236_Org_MidSec")
r_gest <- run_sub(grepl("gestational",   ph$phase, ignore.case = TRUE), "GSE244236_Org_Gestational")
