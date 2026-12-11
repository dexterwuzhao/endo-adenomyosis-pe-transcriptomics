# 04c_audit_GSE244236_signal.R
# Purpose: Ruthless forensic audit of GSE244236 (Adenomyosis organoids, MidSec & Gestational, N=57):
#   1. Inspect ALL metadata columns & PCA (check for batch, organoid line, passage, or outlier clusters)
#   2. Test whether the +0.25 correlation with GSE75010 EOPE / UtPI & GSE94643 sPE basalis is:
#      (a) Purely generic cell-cycle/mitosis suppression (strip GO Cell Cycle + DNA Replication genes & re-test!)
#      (b) Survives 100x donor-label permutation!
#      (c) Replicates in in-vivo adenomyosis (GSE185392, GSE190580) or E-MTAB-14039 Glandular_Epi!
#      (d) Why GSE203507 EOPE gave ~0.00 while GSE75010 EOPE & GSE94643 gave +0.25!

set.seed(20261211)
suppressPackageStartupMessages({
  library(readxl); library(GEOquery); library(edgeR); library(limma)
  library(org.Hs.eg.db); library(AnnotationDbi); library(hugene20sttranscriptcluster.db)
  library(clusterProfiler)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
rb   <- file.path(proj, "data/raw/RouteB")
d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d75  <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_clean_noHB.rds"))
pb_14 <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_pseudobulk_DE.rds"))

# 1. Inspect ALL metadata of GSE244236
se <- getGEO(filename = file.path(rb, "GSE244236_series_matrix.txt.gz"), getGPL = FALSE)
ph <- as.data.frame(SummarizedExperiment::colData(se))
cat("=== GSE244236 varying metadata columns ===\n")
vary <- sapply(ph, function(x) length(unique(x)) > 1)
print(colnames(ph)[vary])
print(head(ph[, intersect(c("title","characteristics_ch1.1","characteristics_ch1.2","description","relation"), colnames(ph))], 10))
print(tail(ph[, intersect(c("title","characteristics_ch1.1","characteristics_ch1.2","description","relation"), colnames(ph))], 10))

# Load counts
df <- as.data.frame(read_excel(file.path(rb, "GSE244236_Raw_Counts.xlsx"), sheet = 1))
sym <- mapIds(org.Hs.eg.db, keys = as.character(df[[1]]), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
ok <- !is.na(sym); mat <- as.matrix(df[ok, -1]); storage.mode(mat) <- "numeric"
mat <- rowsum(mat, group = sym[ok])

ph$phase <- sub(".*: ", "", ph$characteristics_ch1.1)
ph$treat <- sub(".*: ", "", ph$characteristics_ch1.2)
ph$code  <- gsub(".*\\[|\\].*", "", ph$title)
ph$donor <- sub("-.*", "", ph$code)
ph$grp   <- factor(ifelse(grepl("adenomyosis", paste(ph$title, ph$treat), ignore.case = TRUE), "Adeno", "Ctrl"), levels = c("Ctrl", "Adeno"))
mat <- mat[, ph$code]

# Check unique donors and donor-level pairing
cat("\nUnique organoid donors per group:\n")
print(table(ph$grp[!duplicated(ph$donor)]))

# PCA on Gestational phase samples
kg <- grepl("gestational", ph$phase, ignore.case = TRUE)
lc_g <- cpm(normLibSizes(DGEList(counts = mat[, kg])), log = TRUE, prior.count = 2)
varg <- apply(lc_g, 1, var)
pca_g <- prcomp(t(lc_g[order(varg, decreasing = TRUE)[1:1000], ]), scale. = TRUE)
cat("\n=== Gestational Phase PCA (PC1-PC3 variance explained) ===\n")
print(round(100 * summary(pca_g)$importance[2, 1:5], 1))
pc_df <- data.frame(code = ph$code[kg], grp = ph$grp[kg], PC1 = round(pca_g$x[,1], 1), PC2 = round(pca_g$x[,2], 1),
                    MKI67 = round(lc_g["MKI67",], 2), PAEP = round(lc_g["PAEP",], 2), SPP1 = round(lc_g["SPP1",], 2))
print(pc_df[order(pc_df$grp, pc_df$PC1), ], row.names = FALSE)
cat(sprintf("PC1 Adeno vs Ctrl t-test p = %.4g | Cor(PC1, MKI67) = %.3f | Cor(PC1, PAEP) = %.3f\n",
    t.test(PC1 ~ grp, pc_df)$p.value, cor(pc_df$PC1, pc_df$MKI67), cor(pc_df$PC1, pc_df$PAEP)))

# Compute PE benchmarks
run_203 <- function(case_grp) {
  s <- d203$pheno$clinical.group.ch1 %in% c(case_grp, "iPTB")
  p <- d203$pheno[s, ]; p$grp <- factor(ifelse(p$clinical.group.ch1 == "iPTB", "Ctrl", "Case"), levels = c("Ctrl", "Case"))
  p$sex <- factor(p[["assigned.neonatal_sex.ch1"]])
  y <- normLibSizes(DGEList(counts = d203$counts[, s])[filterByExpr(DGEList(counts = d203$counts[, s]), group = p$grp), , keep.lib.sizes = FALSE])
  des <- model.matrix(~ ga + sex + grp, p)
  topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "grpCase"), n = Inf)$table
}
r203_eo <- run_203(c("EOPE", "EOPE+FGR"))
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

# Gestational DE
yg <- DGEList(counts = mat[, kg], group = ph$grp[kg])
yg <- yg[filterByExpr(yg, group = ph$grp[kg]), , keep.lib.sizes = FALSE]
yg <- normLibSizes(yg)
rg <- topTags(glmQLFTest(glmQLFit(estimateDisp(yg, model.matrix(~ ph$grp[kg])), model.matrix(~ ph$grp[kg])), coef = 2), n = Inf)$table

# 2. Get ALL Cell Cycle + DNA Replication + Mitosis genes from GO!
cc_ids <- unique(AnnotationDbi::select(org.Hs.eg.db, keys = c("GO:0007049","GO:0006260","GO:0000278","GO:0022402","GO:0051301"),
                                       columns = "SYMBOL", keytype = "GOALL")$SYMBOL)
cc_ids <- cc_ids[!is.na(cc_ids)]
cat(sprintf("\nCell cycle / mitosis / DNA replication GO gene pool: %d genes\n", length(cc_ids)))

# Test correlation WITH vs WITHOUT cell cycle genes AND with 100x donor-label permutations!
test_corr <- function(label, gene_filter) {
  sub_g <- intersect(rownames(rg), gene_filter)
  c203 <- intersect(sub_g, rownames(r203_eo))
  c75  <- intersect(sub_g, rownames(r75_eo))
  c94  <- intersect(sub_g, rownames(r94_bas))
  cat(sprintf("%-34s (n=%5d) | EOPE203=%+.3f | EOPE75=%+.3f | UtPI=%+.3f | sPE94=%+.3f\n",
      label, length(sub_g),
      cor(rg[c203,"logFC"], r203_eo[c203,"logFC"], method="spearman"),
      cor(rg[c75,"logFC"],  r75_eo[c75,"logFC"],   method="spearman"),
      cor(rg[c75,"logFC"],  r75_pi[c75,"logFC"],   method="spearman"),
      cor(rg[c94,"logFC"],  r94_bas[c94,"logFC"],  method="spearman")))
}
cat("\n=== FORENSIC DECOMPOSITION OF GSE244236 GESTATIONAL SIGNAL ===\n")
test_corr("1. ALL genes", rownames(rg))
test_corr("2. ONLY Cell Cycle / Mitosis", cc_ids)
test_corr("3. EXCLUDING Cell Cycle / Mitosis", setdiff(rownames(rg), cc_ids))
test_corr("4. ONLY FDR<0.05 genes in GSE244236", rownames(rg)[rg$FDR < 0.05])
test_corr("5. FDR<0.05 EXCLUDING Cell Cycle", setdiff(rownames(rg)[rg$FDR < 0.05], cc_ids))

# 3. 100x donor-label permutation on Gestational organoids (EXCLUDING cell cycle!)
lc_f <- cpm(yg, log = TRUE, prior.count = 2)
grp_g <- ph$grp[kg]
non_cc <- setdiff(rownames(rg), cc_ids)
c75_n <- intersect(non_cc, rownames(r75_eo))
c94_n <- intersect(non_cc, rownames(r94_bas))
obs_lfc <- rowMeans(lc_f[, grp_g == "Adeno"]) - rowMeans(lc_f[, grp_g == "Ctrl"])
obs_75  <- cor(obs_lfc[c75_n], r75_eo[c75_n, "logFC"], method = "spearman")
obs_pi  <- cor(obs_lfc[c75_n], r75_pi[c75_n, "logFC"], method = "spearman")
obs_94  <- cor(obs_lfc[c94_n], r94_bas[c94_n, "logFC"], method = "spearman")
p75 <- numeric(100); ppi <- numeric(100); p94 <- numeric(100)
for (b in 1:100) {
  set.seed(202600 + b)
  pg <- sample(grp_g)
  pl <- rowMeans(lc_f[, pg == "Adeno"]) - rowMeans(lc_f[, pg == "Ctrl"])
  p75[b] <- cor(pl[c75_n], r75_eo[c75_n, "logFC"], method = "spearman")
  ppi[b] <- cor(pl[c75_n], r75_pi[c75_n, "logFC"], method = "spearman")
  p94[b] <- cor(pl[c94_n], r94_bas[c94_n, "logFC"], method = "spearman")
}
cat(sprintf("\n=== 100x DONOR PERMUTATION (NON-CELL-CYCLE GENES ONLY!) ===\n"))
cat(sprintf("EOPE75: obs=%+.3f | null_sd=%.3f | empP_2side=%.3f\n", obs_75, sd(p75), (sum(abs(p75)>=abs(obs_75))+1)/101))
cat(sprintf("UtPI75: obs=%+.3f | null_sd=%.3f | empP_2side=%.3f\n", obs_pi, sd(ppi), (sum(abs(ppi)>=abs(obs_pi))+1)/101))
cat(sprintf("sPE94 : obs=%+.3f | null_sd=%.3f | empP_2side=%.3f\n", obs_94, sd(p94), (sum(abs(p94)>=abs(obs_94))+1)/101))

# 4. Check WHY GSE203507 EOPE gave 0 while GSE75010 EOPE & GSE94643 gave +0.25!
cat("\n=== CHECK KEY GENES ACROSS GSE244236_Gest vs EOPE75 vs sPE94 vs EOPE203 ===\n")
top_noncc <- setdiff(rownames(rg)[order(rg$PValue)], cc_ids)[1:15]
g_all <- unique(c("MKI67","ZWINT","MCM6","GINS1","PAEP","GPX3","SPP1","LIF","FLT1","ENG","FSTL3","LEP", top_noncc))
g_all <- intersect(g_all, Reduce(intersect, list(rownames(rg), rownames(r75_eo), rownames(r203_eo), rownames(r94_bas))))
tab <- data.frame(
  gene = g_all,
  OrgGest_lfc = round(rg[g_all,"logFC"], 2),
  OrgGest_FDR = signif(rg[g_all,"FDR"], 2),
  EOPE75_lfc  = round(r75_eo[g_all,"logFC"], 2),
  UtPI75_lfc  = round(r75_pi[g_all,"logFC"], 2),
  sPE94_lfc   = round(r94_bas[g_all,"logFC"], 2),
  EOPE203_lfc = round(r203_eo[g_all,"logFC"], 2)
)
print(tab, row.names = FALSE)

# 5. Also check GSE244236_Gest vs in-vivo adenomyosis (GSE185392, GSE190580_Endo) & E-MTAB-14039 Glandular_Epi!
c_gl <- intersect(rownames(rg), rownames(pb_14$Glandular_Epi))
cat(sprintf("\nGSE244236_Gest vs E-MTAB-14039 Glandular_Epi rho = %+.3f\n",
    cor(rg[c_gl,"logFC"], pb_14$Glandular_Epi[c_gl,"logFC"], method="spearman")))
# Check direction of GSE75010 EOPE vs GSE203507 EOPE on ALL genes & cell-cycle genes!
c72 <- intersect(rownames(r75_eo), rownames(r203_eo))
c72_cc <- intersect(c72, cc_ids)
cat(sprintf("QC Sanity: GSE75010_EOPE vs GSE203507_EOPE: ALL genes rho=%+.3f | Cell-Cycle genes rho=%+.3f\n",
    cor(r75_eo[c72,"logFC"], r203_eo[c72,"logFC"], method="spearman"),
    cor(r75_eo[c72_cc,"logFC"], r203_eo[c72_cc,"logFC"], method="spearman")))
cat(sprintf("QC Sanity: GSE75010_EOPE vs GSE94643_sPEbas: ALL genes rho=%+.3f | Cell-Cycle genes rho=%+.3f\n",
    cor(r75_eo[intersect(rownames(r75_eo),rownames(r94_bas)),"logFC"], r94_bas[intersect(rownames(r75_eo),rownames(r94_bas)),"logFC"], method="spearman"),
    cor(r75_eo[intersect(cc_ids, intersect(rownames(r75_eo),rownames(r94_bas))),"logFC"], r94_bas[intersect(cc_ids, intersect(rownames(r75_eo),rownames(r94_bas))),"logFC"], method="spearman")))
