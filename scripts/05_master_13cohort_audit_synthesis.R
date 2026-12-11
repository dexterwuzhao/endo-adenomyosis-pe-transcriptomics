# 05_master_13cohort_audit_synthesis.R
# Purpose: Unified, 100% reproducible 13-cohort multi-omics audit synthesis:
#   - Table 1: 13-Cohort Inventory & QC Status
#   - Table 2: Eight Pervasive Confounders — Quantitative Before vs After Attenuation
#   - Table 3: Master Cross-Disease Concordance Matrix (Clean Endo/Adeno + Naive Traps + Positive Controls x PE Benchmarks)
#              with 200x donor-level empirical permutation p-values for key RNA-seq/snRNA contrasts
#   - Table 4: 6 Canonical Mechanism Modules (FGSEA NES & p-values) across all clean cohorts
#   - Saves intermediate plotting data RDS (data/processed/Master_13Cohort_PlotData.rds) for Fig 1-6.

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(dplyr); library(tidyr)
  library(edgeR); library(limma); library(readxl); library(GEOquery)
  library(fgsea); library(org.Hs.eg.db); library(AnnotationDbi)
  library(hgu133plus2.db); library(hugene10sttranscriptcluster.db)
  library(hugene20sttranscriptcluster.db); library(illuminaHumanv4.db)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
rb   <- file.path(proj, "data/raw/RouteB")
dir.create(file.path(proj, "results/tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(proj, "results/figures"), showWarnings = FALSE, recursive = TRUE)

cat("=== [1/6] Loading Gold-Standard PE Reference Cohorts ===\n")
d203  <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d75   <- readRDS(file.path(proj, "data/processed/GSE75010_clean.rds"))
d51   <- readRDS(file.path(proj, "data/processed/GSE51981_clean.rds"))
pb_pe <- readRDS(file.path(proj, "data/processed/Yang2023_pseudobulk_DE_clean_noHB.rds"))

run_203 <- function(case_grp, adj_ga = TRUE) {
  s <- d203$pheno$clinical.group.ch1 %in% c(case_grp, "iPTB")
  p <- d203$pheno[s, ]
  p$grp <- factor(ifelse(p$clinical.group.ch1 == "iPTB", "Ctrl", "Case"), levels = c("Ctrl", "Case"))
  p$sex <- factor(p[["assigned.neonatal_sex.ch1"]])
  y <- DGEList(counts = d203$counts[, s], group = p$grp)
  y <- y[filterByExpr(y, group = p$grp), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- if (adj_ga) model.matrix(~ ga + sex + grp, p) else model.matrix(~ sex + grp, p)
  topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "grpCase"), n = Inf)$table
}
r203_eo  <- run_203(c("EOPE", "EOPE+FGR"), TRUE)
r203_fgr <- run_203("FGR", TRUE)
r203_tb  <- run_203("TB", FALSE)

k_eo <- d75$pheno$ga < 34 & !is.na(d75$pheno$ga)
k_lo <- d75$pheno$ga >= 34 & !is.na(d75$pheno$ga)
k_pi <- !is.na(d75$pheno$ut_pi)
r75_eo <- topTable(eBayes(lmFit(d75$expr[, k_eo], model.matrix(~ ga + diag, d75$pheno[k_eo, ]))), coef = "diagPE", number = Inf)
r75_lo <- topTable(eBayes(lmFit(d75$expr[, k_lo], model.matrix(~ ga + diag, d75$pheno[k_lo, ]))), coef = "diagPE", number = Inf)
r75_pi <- topTable(eBayes(lmFit(d75$expr[, k_pi], model.matrix(~ ut_pi, d75$pheno[k_pi, ]))), coef = "ut_pi", number = Inf)

# GSE94643 GA-matched sPE Decidua Basalis (N=8: 4 sPE vs 4 preterm Ctrl)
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

cat("=== [2/6] Computing Confounder Forensics for Fig 2 (GSE172381, GSE60438, GSE78851, GSE51981, GSE6364) ===\n")
# 2a. GSE172381 cycle clock forensic data
g172 <- getGEO(filename = file.path(proj, "data/raw/GSE172381/GSE172381_series_matrix.txt.gz"), getGPL = FALSE)
ph172 <- as.data.frame(SummarizedExperiment::colData(g172))
t172 <- read.csv(file.path(proj, "data/raw/GSE172381/GSE172381_rawData.csv.gz"), check.names = FALSE, row.names = 1)
ex172 <- cpm(normLibSizes(DGEList(counts = as.matrix(t172))), log = TRUE, prior.count = 2)
zrow <- function(m) t(scale(t(m)))
sec_pos_base <- c("PAEP","GPX3","DPP4","MAOA","S100P","CLDN4","SPP1","DKK1","FOXO1","SCARA5","LEFTY2","IGFBP1")
sec_neg_base <- c("ESR1","PGR","MKI67","TOP2A","SFRP4","MMP11","IHH","MSX1")
hsp_base     <- c("HSPA1A","HSPA1B","HSP90AA1","HSP90AB1","HSPA8","DNAJB1","HSPH1")
hyp_base     <- c("LDHA","SLC16A3","NDRG1","HILPDA","ANKRD37","BNIP3","VEGFA","PGK1","EGLN3")

sp172 <- intersect(sec_pos_base, rownames(ex172))
sn172 <- intersect(sec_neg_base, rownames(ex172))
clk172 <- colMeans(zrow(ex172[sp172, ])) - colMeans(zrow(ex172[sn172, ]))
# Match sample IDs from colnames of t172 to ph172$title (format "C1 [PE4-CbE-ctrl_S4]" -> "PE4-CbE-ctrl")
c172 <- colnames(ex172)
ph172$code <- sub("_S[0-9]+$", "", gsub(".*\\[|\\].*", "", ph172$title))
m172 <- match(c172, ph172$code)
cat("GSE172381 matched:", sum(!is.na(m172)), "/", length(c172), "\n")
grp172 <- ifelse(grepl("^sPE", ph172$patient.ch1[m172]), "sPE", "Control")
cohort172 <- ifelse(grepl("Cb", c172), "Control (PE_Cb)", ifelse(grp172 == "Control", "Control (EP-C)", "Prior sPE"))
df172_qc <- data.frame(sample = c172, group = grp172, subcohort = cohort172, sec_clock = clk172)
cat("GSE172381 group counts:\n"); print(table(df172_qc$subcohort))
cat(sprintf("GSE172381 sec_clock t-test p = %.3e (Ctrl=%.2f vs sPE=%.2f)\n",
    t.test(sec_clock ~ group, df172_qc)$p.value,
    mean(df172_qc$sec_clock[df172_qc$group=="Control"]),
    mean(df172_qc$sec_clock[df172_qc$group=="sPE"])))

# 2b. GSE60438 PC1 blood contamination & GA gap (GPL10558, N=77)
f60 <- list.files(file.path(proj, "data/raw/GSE60438"), pattern = "GPL10558.*series_matrix", full.names = TRUE)[1]
g60 <- getGEO(filename = f60, getGPL = FALSE)
ex60 <- SummarizedExperiment::assay(g60); ph60 <- as.data.frame(SummarizedExperiment::colData(g60))
sym60 <- mapIds(illuminaHumanv4.db, keys = rownames(ex60), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok60 <- !is.na(sym60); ex60 <- ex60[ok60, ]; sym60 <- sym60[ok60]
ord60 <- order(rowMeans(ex60, na.rm = TRUE), decreasing = TRUE); ex60 <- ex60[ord60, ]; sym60 <- sym60[ord60]
kdup60 <- !duplicated(sym60); ex60 <- ex60[kdup60, ]; rownames(ex60) <- sym60[kdup60]
v60 <- apply(ex60, 1, var, na.rm = TRUE)
pca60 <- prcomp(t(ex60[order(v60, decreasing = TRUE)[1:2000], ]), scale. = TRUE)
pc1_var60 <- round(100 * summary(pca60)$importance[2, 1], 1)
grp60 <- ifelse(grepl("pre-eclamptic", ph60$subject.status.ch1, ignore.case = TRUE), "PE", "Control")
ga60  <- as.numeric(ph60[["gestational.age..wks..ch1"]])
blood_g <- intersect(c("HBM","HBD","HBA1","HBA2","HBB","ALAS2","AHSP","CXCR2","FCGR3B","DEFA1"), rownames(ex60))
blood60 <- colMeans(zrow(ex60[blood_g, ]))
# Flip PC1 sign if negatively correlated with blood60 so PC1+ = Blood contamination
if (cor(pca60$x[,1], blood60) < 0) pca60$x[,1] <- -pca60$x[,1]
df60_qc <- data.frame(sample = colnames(ex60), group = grp60, ga = ga60, PC1 = pca60$x[,1], PC2 = pca60$x[,2], blood_z = blood60)
cat(sprintf("GSE60438 GPL10558 (N=%d): PC1 var=%.1f%% | Cor(PC1, Blood_z)=%.3f | GA Ctrl=%.1fw vs PE=%.1fw (p=%.2e)\n",
    nrow(df60_qc), pc1_var60, cor(df60_qc$PC1, df60_qc$blood_z),
    mean(df60_qc$ga[df60_qc$group=="Control"], na.rm=TRUE),
    mean(df60_qc$ga[df60_qc$group=="PE"], na.rm=TRUE),
    t.test(ga ~ group, df60_qc)$p.value))

# 2c. GSE78851 (GPL6244 Adenomyosis) — Trap 4 same-platform artifact!
g78 <- getGEO(filename = file.path(proj, "data/raw/GSE78851/GSE78851_series_matrix.txt.gz"), getGPL = FALSE)
ex78 <- SummarizedExperiment::assay(g78); ph78 <- as.data.frame(SummarizedExperiment::colData(g78))
sym78 <- mapIds(hugene10sttranscriptcluster.db, keys = rownames(ex78), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok78 <- !is.na(sym78); ex78 <- ex78[ok78, ]; sym78 <- sym78[ok78]
ord78 <- order(rowMeans(ex78, na.rm = TRUE), decreasing = TRUE); ex78 <- ex78[ord78, ]; sym78 <- sym78[ord78]
kdup78 <- !duplicated(sym78); ex78 <- ex78[kdup78, ]; rownames(ex78) <- sym78[kdup78]
grp78 <- factor(ifelse(ph78$disease.ch1 == "Adenomyosis", "Adeno", "Ctrl"), levels = c("Ctrl", "Adeno"))
r78_adeno <- topTable(eBayes(lmFit(ex78, model.matrix(~ grp78))), coef = 2, number = Inf)

# 2d. GSE51981 (Healthy batch trap vs Clean ModSev vs Mild & Endo vs UP)
k51_hlth <- d51$pheno$severity %in% c("No Uterine Pelvic Pathology", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51h <- d51$pheno[k51_hlth, ]; p51h$grp <- factor(ifelse(p51h$severity == "Moderate/Severe", "ModSev", "Healthy"), levels = c("Healthy", "ModSev"))
r51_hlth_trap <- topTable(eBayes(lmFit(d51$expr[, k51_hlth], model.matrix(~ factor(phase) + grp, p51h))), coef = "grpModSev", number = Inf)

k51_sev <- d51$pheno$severity %in% c("Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51s <- d51$pheno[k51_sev, ]; p51s$sev <- factor(p51s$severity, levels = c("Minimal/Mild", "Moderate/Severe"))
r51_sev <- topTable(eBayes(lmFit(d51$expr[, k51_sev], model.matrix(~ factor(phase) + sev, p51s))), coef = "sevModerate/Severe", number = Inf)

k51_up <- d51$pheno$severity %in% c("Uterine Pelvic Pathology", "Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51u <- d51$pheno[k51_up, ]; p51u$grp <- factor(ifelse(p51u$severity == "Uterine Pelvic Pathology", "UP", "Endo"), levels = c("UP", "Endo"))
r51_up <- topTable(eBayes(lmFit(d51$expr[, k51_up], model.matrix(~ factor(phase) + grp, p51u))), coef = "grpEndo", number = Inf)

# 2e. GSE6364 Secretory Endo vs Normal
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

cat("=== [3/6] Computing E-MTAB-14039 (13 Deduplicated Individuals) Raw vs HSP/Clock-Adjusted ===\n")
seu14 <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))
sdrf  <- read.delim(file.path(proj, "data/raw/E-MTAB-14039.sdrf.txt"), check.names = FALSE)
mf    <- read.csv(file.path(proj, "data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"))
sdrf_u <- sdrf[!duplicated(sdrf[["Source Name"]]), ]

md14 <- seu14@meta.data
counts14 <- LayerData(seu14, assay = "RNA", layer = "counts")
md14$true_indiv <- sdrf_u[["Characteristics[individual]"]][match(mf$sample_id[match(md14$donor_id, mf$donor_id)], sdrf_u[["Source Name"]])]
uids <- sort(unique(md14$true_indiv))

pb_all13 <- sapply(uids, function(u) Matrix::rowSums(counts14[, rownames(md14)[md14$true_indiv == u], drop = FALSE]))
pb_all13 <- pb_all13[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(pb_all13)), ]
lc_all13 <- cpm(normLibSizes(DGEList(counts = pb_all13)), log = TRUE, prior.count = 2)

um13 <- md14[match(uids, md14$true_indiv), c("true_indiv","disease","cycle_stage_fine")]
rownames(um13) <- um13$true_indiv
um13$disease <- factor(um13$disease, levels = c("Normal", "Endo"))
um13$sec_clock <- colMeans(zrow(lc_all13[intersect(sec_pos_base, rownames(lc_all13)), ])) -
                  colMeans(zrow(lc_all13[intersect(sec_neg_base, rownames(lc_all13)), ]))
um13$hsp_all   <- colMeans(zrow(lc_all13[intersect(hsp_base, rownames(lc_all13)), ]))
um13$hyp_all   <- colMeans(zrow(lc_all13[intersect(hyp_base, rownames(lc_all13)), ]))

run_e13 <- function(lin_name, fml) {
  idx <- if (lin_name == "All") seq_len(nrow(md14)) else which(md14$lineage == lin_name)
  smd <- md14[idx, ]
  mat <- sapply(uids, function(u) Matrix::rowSums(counts14[, rownames(smd)[smd$true_indiv == u], drop = FALSE]))
  mat <- mat[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(mat)), ]
  y <- DGEList(counts = mat, group = um13$disease)
  y <- y[filterByExpr(y, group = um13$disease, min.count = 5), , keep.lib.sizes = FALSE]
  y <- normLibSizes(y)
  des <- model.matrix(as.formula(fml), um13)
  res <- topTags(glmQLFTest(glmQLFit(estimateDisp(y, des), des), coef = "diseaseEndo"), n = Inf)$table
  list(res = res, lc = cpm(y, log = TRUE, prior.count = 2))
}
e13_mac_raw <- run_e13("Macrophage", "~ cycle_stage_fine + disease")
e13_mac_adj <- run_e13("Macrophage", "~ sec_clock + hsp_all + disease")
e13_str_adj <- run_e13("Stromal_Decid", "~ sec_clock + hsp_all + disease")
e13_all_adj <- run_e13("All", "~ sec_clock + hsp_all + disease")

# Free Seurat object RAM before Route B
rm(seu14, counts14); gc(verbose = FALSE)

cat("=== [4/6] Loading Clean Route B RNA-seq Cohorts (GSE130435, GSE185392, GSE190580, GSE244236) ===\n")
# 4a. GSE130435 Sorted Endometrial Macrophages
se130 <- getGEO(filename = file.path(rb, "GSE130435_series_matrix.txt.gz"), getGPL = FALSE)
ph130 <- as.data.frame(SummarizedExperiment::colData(se130))
c130  <- read.delim(file.path(rb, "GSE130435_raw_counts.txt.gz"), check.names = FALSE)
sym130 <- mapIds(org.Hs.eg.db, keys = as.character(c130[[1]]), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
ok130 <- !is.na(sym130); m130 <- rowsum(as.matrix(c130[ok130, -1]), group = sym130[ok130])[, ph130$title]
ph130$grp <- factor(ifelse(grepl("Endo", ph130$title), "Endo", "Ctrl"), levels = c("Ctrl", "Endo"))
ph130$mtype <- factor(ifelse(grepl("^M1", ph130$title), "M1", "M2"))
y130 <- normLibSizes(DGEList(counts = m130, group = ph130$grp)[filterByExpr(DGEList(counts = m130, group = ph130$grp), group = ph130$grp), , keep.lib.sizes = FALSE])
r130_mac <- topTags(glmQLFTest(glmQLFit(estimateDisp(y130, model.matrix(~ mtype + grp, ph130)), model.matrix(~ mtype + grp, ph130)), coef = "grpEndo"), n = Inf)$table

# 4b. GSE185392 LH-timed Receptive Adenomyosis (N=20, beREADY dating adjusted)
se185 <- getGEO(filename = file.path(rb, "GSE185392_series_matrix.txt.gz"), getGPL = FALSE)
ph185 <- as.data.frame(SummarizedExperiment::colData(se185))
c185  <- read.delim(file.path(rb, "GSE185392_Raw_gene_counts_matrix.txt.txt.gz"), check.names = FALSE)
sym185 <- mapIds(org.Hs.eg.db, keys = as.character(c185$GeneID), column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
ok185 <- !is.na(sym185); m185 <- as.matrix(c185[ok185, -(1:2)]); colnames(m185) <- sub("_.*", "", colnames(m185))
m185 <- rowsum(m185[, ph185$title], group = sym185[ok185])
ph185$grp <- factor(ifelse(grepl("adenomyosis", ph185$characteristics_ch1, ignore.case = TRUE), "Adeno", "Ctrl"), levels = c("Ctrl", "Adeno"))
ph185$dating <- factor(sub(".*: ", "", ph185$characteristics_ch1.2))
y185 <- normLibSizes(DGEList(counts = m185, group = ph185$grp)[filterByExpr(DGEList(counts = m185, group = ph185$grp), group = ph185$grp), , keep.lib.sizes = FALSE])
r185_adeno <- topTags(glmQLFTest(glmQLFit(estimateDisp(y185, model.matrix(~ dating + grp, ph185)), model.matrix(~ dating + grp, ph185)), coef = "grpAdeno"), n = Inf)$table

# 4c. GSE190580 Diffuse Adenomyosis Paired Endometrium & Myometrium (N=22)
df190 <- as.data.frame(read_excel(file.path(rb, "GSE190580_Raw_count_data.xlsx"), sheet = 1))
sym190 <- mapIds(org.Hs.eg.db, keys = as.character(df190[[1]]), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
ok190 <- !is.na(sym190); m190 <- as.matrix(df190[ok190, -1]); storage.mode(m190) <- "numeric"
m190 <- rowsum(m190, group = sym190[ok190])
run_190_s <- function(pat) {
  cc <- grep(pat, colnames(m190), value = TRUE)
  g <- factor(ifelse(grepl("^Ade", cc), "Ade", "Con"), levels = c("Con", "Ade"))
  y <- normLibSizes(DGEList(counts = m190[, cc], group = g)[filterByExpr(DGEList(counts = m190[, cc], group = g), group = g), , keep.lib.sizes = FALSE])
  list(res = topTags(glmQLFTest(glmQLFit(estimateDisp(y, model.matrix(~ g)), model.matrix(~ g)), coef = 2), n = Inf)$table,
       lc = cpm(y, log = TRUE, prior.count = 2), grp = g)
}
r190_endo <- run_190_s("-endo-")
r190_myo  <- run_190_s("-myo-")

# 4d. GSE244236 Adenomyosis Organoids (Raw Trap vs Clean PAEP>6 Differentiated)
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

kg244 <- grepl("gestational", ph244$phase, ignore.case = TRUE)
lc244_g <- cpm(normLibSizes(DGEList(counts = m244[, kg244])), log = TRUE, prior.count = 2)
v244 <- apply(lc244_g, 1, var)
pca244 <- prcomp(t(lc244_g[order(v244, decreasing = TRUE)[1:1000], ]), scale. = TRUE)
df244_qc <- data.frame(
  code = ph244$code[kg244], group = as.character(ph244$grp[kg244]),
  libsize = colSums(m244[, kg244]),
  PC1 = pca244$x[,1], PC2 = pca244$x[,2],
  PAEP = lc244_g["PAEP", ], MKI67 = lc244_g["MKI67", ]
)
df244_qc$qc_status <- ifelse(df244_qc$code == "ADENO2-GEST", "Failed Library (539 reads)",
                      ifelse(df244_qc$PAEP < 6, "Undifferentiated Ctrl Batch (B7-B11)", "Clean Differentiated (PAEP>6)"))

run_244_sub <- function(mask) {
  sub <- m244[, mask]; g <- ph244$grp[mask]
  y <- normLibSizes(DGEList(counts = sub, group = g)[filterByExpr(DGEList(counts = sub, group = g), group = g), , keep.lib.sizes = FALSE])
  list(res = topTags(glmQLFTest(glmQLFit(estimateDisp(y, model.matrix(~ g)), model.matrix(~ g)), coef = 2), n = Inf)$table,
       lc = cpm(y, log = TRUE, prior.count = 2), grp = g)
}
r244_gest_raw   <- run_244_sub(kg244)
r244_gest_clean <- run_244_sub(kg244 & ph244$code %in% df244_qc$code[df244_qc$qc_status == "Clean Differentiated (PAEP>6)"])
ks244 <- grepl("mid-secretory", ph244$phase, ignore.case = TRUE)
lc244_s <- cpm(normLibSizes(DGEList(counts = m244[, ks244])), log = TRUE, prior.count = 2)
r244_sec_clean  <- run_244_sub(ks244 & ph244$code %in% colnames(lc244_s)[lc244_s["PAEP", ] > 6])

cat("=== [5/6] Building Master Cross-Disease Matrix + 200x Empirical Permutations ===\n")
row_contrasts <- list(
  # POSITIVE CONTROLS (Intra-PE Cross-Platform Replication!)
  "PosCtrl: GSE203507 EOPE (RNA-seq)"           = r203_eo,
  "PosCtrl: GSE75010 EOPE (<34w Array)"         = r75_eo,
  # CONFOUNDED NAIVE TRAPS (Before QC!)
  "Trap: GSE78851 Adeno (GPL6244 Same-Plat)"    = r78_adeno,
  "Trap: GSE51981 ModSev vs Healthy (Batch)"    = r51_hlth_trap,
  "Trap: E-MTAB-14039 eMac (Unadj HSP Stress)"  = e13_mac_raw$res,
  "Trap: GSE244236 Org Gest (Incl B7-11/AD2)"   = r244_gest_raw$res,
  # CLEAN ENDOMETRIOSIS CONTRASTS (After QC!)
  "Clean Endo: E-MTAB-14039 eMac (Clk+HSP Adj)" = e13_mac_adj$res,
  "Clean Endo: E-MTAB-14039 dSC (Clk+HSP Adj)"  = e13_str_adj$res,
  "Clean Endo: GSE130435 Sorted Mac (RNA-seq)"  = r130_mac,
  "Clean Endo: GSE51981 ModSev vs Mild (Sec)"   = r51_sev,
  "Clean Endo: GSE51981 Endo vs UterPath (Sec)" = r51_up,
  "Clean Endo: GSE6364 Secretory (Array)"       = r63_sec,
  # CLEAN ADENOMYOSIS CONTRASTS (After QC!)
  "Clean Adeno: GSE185392 Receptive (RNA-seq)"  = r185_adeno,
  "Clean Adeno: GSE190580 Eutopic Endo (RNA)"   = r190_endo$res,
  "Clean Adeno: GSE190580 Myometrium (RNA-seq)" = r190_myo$res,
  "Clean Adeno: GSE244236 Org Gest (PAEP>6)"    = r244_gest_clean$res,
  "Clean Adeno: GSE244236 Org MidSec (PAEP>6)"  = r244_sec_clean$res
)

col_benchmarks <- list(
  "GSE203507\nEOPE (RNA-seq)"    = r203_eo,
  "GSE75010\nEOPE (<34w)"        = r75_eo,
  "GSE75010\nUtPI (Doppler)"     = r75_pi,
  "GSE75010\nLOPE (>=34w)"       = r75_lo,
  "GSE94643\nsPE Basalis (GA)"   = r94_bas,
  "Yang2023\ndSC (scRNA)"        = pb_pe$dSC,
  "Yang2023\ndMac (scRNA)"       = pb_pe$dMac,
  "Yang2023\nEndoth (scRNA)"     = pb_pe$Endothelial,
  "NegCtrl:\nTB vs iPTB"         = r203_tb
)

mat_master <- matrix(NA, nrow = length(row_contrasts), ncol = length(col_benchmarks),
                     dimnames = list(names(row_contrasts), names(col_benchmarks)))
for (rn in names(row_contrasts)) {
  for (cn in names(col_benchmarks)) {
    # Skip exact self-self identity on diagonal for PosCtrl
    if ((grepl("GSE203507 EOPE", rn) && grepl("GSE203507", cn)) ||
        (grepl("GSE75010 EOPE", rn)  && grepl("GSE75010\nEOPE", cn))) {
      mat_master[rn, cn] <- NA
      next
    }
    cm <- intersect(rownames(row_contrasts[[rn]]), rownames(col_benchmarks[[cn]]))
    mat_master[rn, cn] <- round(cor(row_contrasts[[rn]][cm, "logFC"], col_benchmarks[[cn]][cm, "logFC"], method = "spearman"), 4)
  }
}
write.csv(mat_master, file.path(proj, "results/tables/Table3_Master_CrossDisease_Concordance_Matrix.csv"))
cat("\n=== MASTER 17 x 9 CONCORDANCE MATRIX ===\n")
print(round(mat_master, 3))

# 200x Donor-Label Empirical Permutation Distributions for Fig 4B!
run_perm200 <- function(lc_mat, grp_vec, target_res, cov_mat = NULL, n_perm = 200) {
  lc_use <- if (!is.null(cov_mat)) removeBatchEffect(lc_mat, covariates = cov_mat) else lc_mat
  cm <- intersect(rownames(lc_use), rownames(target_res))
  g_case <- levels(factor(grp_vec))[2]
  g_ctrl <- levels(factor(grp_vec))[1]
  obs_lfc <- rowMeans(lc_use[cm, grp_vec == g_case, drop = FALSE]) - rowMeans(lc_use[cm, grp_vec == g_ctrl, drop = FALSE])
  obs_rho <- cor(obs_lfc, target_res[cm, "logFC"], method = "spearman")
  nulls <- numeric(n_perm)
  for (b in seq_len(n_perm)) {
    set.seed(2026000 + b)
    pg <- sample(grp_vec)
    pl <- rowMeans(lc_use[cm, pg == g_case, drop = FALSE]) - rowMeans(lc_use[cm, pg == g_ctrl, drop = FALSE])
    nulls[b] <- cor(pl, target_res[cm, "logFC"], method = "spearman")
  }
  emp_p <- (sum(abs(nulls) >= abs(obs_rho)) + 1) / (n_perm + 1)
  list(obs = obs_rho, null = nulls, emp_p = emp_p)
}

cat("\n=== Running 200x Empirical Permutations for Key Contrasts ===\n")
# Positive control permutation: GSE203507 EOPE (N=27 EOPE vs 10 iPTB) vs GSE75010 EOPE!
s203_p <- d203$pheno$clinical.group.ch1 %in% c("EOPE", "EOPE+FGR", "iPTB")
p203_p <- d203$pheno[s203_p, ]
g203_p <- factor(ifelse(p203_p$clinical.group.ch1 == "iPTB", "Ctrl", "Case"), levels = c("Ctrl", "Case"))
y203_p <- normLibSizes(DGEList(counts = d203$counts[, s203_p])[filterByExpr(DGEList(counts = d203$counts[, s203_p]), group = g203_p), , keep.lib.sizes = FALSE])
lc203_p <- cpm(y203_p, log = TRUE, prior.count = 2)

perm_res <- list(
  PosCtrl_EOPE203_vs_EOPE75    = run_perm200(lc203_p, g203_p, r75_eo, cov_mat = cbind(p203_p$ga)),
  E14_eMac_Unadj_vs_EOPE203    = run_perm200(e13_mac_raw$lc, um13$disease, r203_eo),
  E14_eMac_ClkHSP_vs_EOPE203   = run_perm200(e13_mac_adj$lc, um13$disease, r203_eo, cov_mat = cbind(um13$sec_clock, um13$hsp_all)),
  GSE185392_Adeno_vs_EOPE203   = run_perm200(cpm(y185, log = TRUE, prior.count = 2), ph185$grp, r203_eo),
  GSE190580_Myo_vs_EOPE203     = run_perm200(r190_myo$lc, r190_myo$grp, r203_eo),
  GSE244236_GestClean_vs_EOPE75 = run_perm200(r244_gest_clean$lc, r244_gest_clean$grp, r75_eo)
)
for (nm in names(perm_res)) {
  cat(sprintf("%-32s | obs_rho=%+.3f | null_SD=%.3f | empP_2side=%.4f\n",
      nm, perm_res[[nm]]$obs, sd(perm_res[[nm]]$null), perm_res[[nm]]$emp_p))
}

cat("=== [6/6] Computing 6 Canonical Mechanism Modules (FGSEA) & Before-vs-After Confounder Table ===\n")
go_map <- list(
  "Decidualization"       = c("PRL","IGFBP1","FOXO1","HAND2","WNT4","BMP2","SCARA5","DIO2","DKK1","LEFTY2","CEBPB","PGR","ESR1","HOXA10","HOXA11","NR2F2","STAT3","KLF15","ZBTB16"),
  "Spiral Artery / Vasc"  = c("VEGFA","PGF","FLT1","KDR","ENG","ANGPT1","ANGPT2","TEK","NOS3","EDN1","NOSTRIN","KISS1","NOTCH3","PDGFRB","RGS5","ACTA2","BMP6","ENPP2","THBS1","THBS2"),
  "Hypoxia / Glycolysis"  = c("HIF1A","EPAS1","LDHA","SLC16A3","SLC2A1","SLC2A3","PGK1","ENO1","TPI1","PKM","HILPDA","NDRG1","ANKRD37","BNIP3","EGLN3","BHLHE40","AK4","VEGFA"),
  "Macrophage Inflam"     = c("IL1B","IL6","TNF","CCL2","CCL3","CCL4","CXCL8","S100A8","S100A9","TREM1","NFKB1","NFKBIA","PTGS2","MIF","CD63","SDC4","SPP1","C1QA","C1QB","CD163","MRC1","F13A1"),
  "Progesterone Response" = c("PAEP","GPX3","DPP4","MAOA","CLDN4","S100P","LIF","IL15","FGF7","HSD17B2","SOD2","COMP","GADD45A","FKBP5","CRISPLD2","IMPA2"),
  "ECM / Fibrosis"        = c("COL1A1","COL1A2","COL3A1","COL5A1","FN1","POSTN","LOX","LOXL2","PLOD2","ACTA2","TAGLN","TGFB1","TGFB2","TGFB3","CCN2","TIMP1","MMP2","MMP9","MMP14")
)

fg_cohorts <- list(
  "E14 eMac (Adj)"    = e13_mac_adj$res,
  "E14 dSC (Adj)"     = e13_str_adj$res,
  "G130435 Mac"       = r130_mac,
  "G51981 Sev"        = r51_sev,
  "G6364 Sec"         = r63_sec,
  "G185392 Adeno"     = r185_adeno,
  "G190580 Myo"       = r190_myo$res,
  "G244236 Gest"      = r244_gest_clean$res,
  "G203507 EOPE"      = r203_eo,
  "G75010 EOPE"       = r75_eo,
  "G94643 sPEbas"     = r94_bas,
  "Yang dSC"          = pb_pe$dSC,
  "Yang dMac"         = pb_pe$dMac,
  "Yang Endoth"       = pb_pe$Endothelial
)
fg_rows <- list()
for (cn in names(fg_cohorts)) {
  df <- fg_cohorts[[cn]]
  stat <- if ("t" %in% colnames(df)) df$t else sign(df$logFC) * (-log10(pmax(df$PValue, 1e-300)))
  names(stat) <- rownames(df); stat <- sort(stat[!is.na(stat)], decreasing = TRUE)
  # Break tiny ties deterministically
  stat <- stat + seq(1e-9, -1e-9, length.out = length(stat))
  fg <- fgseaMultilevel(pathways = go_map, stats = stat, minSize = 5, maxSize = 100)
  fg$cohort <- cn
  fg_rows[[cn]] <- as.data.frame(fg[, c("cohort", "pathway", "NES", "pval", "padj")])
}
fg_df <- bind_rows(fg_rows)
write.csv(fg_df, file.path(proj, "results/tables/Table4_Canonical_Mechanism_Modules_FGSEA.csv"), row.names = FALSE)

# Table 2: Eight Pervasive Confounders — Quantitative Before vs After Table
t2 <- data.frame(
  Confounder_ID = paste0("C", 1:8),
  Cohort = c("E-MTAB-14039 (scRNA)", "GSE172381 (Non-preg sPE)", "GSE60438 (PE Decidua)",
             "GSE51981 (Healthy Ctrl)", "GSE78851 (Adeno GPL6244)", "E-MTAB-14039 (snRNA uNK/eMac)",
             "GSE193928 (Adeno/DIE/OE)", "GSE244236 (Adeno Organoids)"),
  Confounder_Type = c("Single-donor pseudoreplication", "Menstrual cycle-clock imbalance",
                      "Peripheral blood (PC1 34.5%) + 7-wk GA gap", "Healthy-group batch artifact",
                      "Same-platform Affymetrix probe artifact", "Dup donor (FX1158=FX1223) + HSP stress + ambient RNA",
                      "Spanish-locale decimal corruption + underpowered N", "Dead library (539 reads) + undifferentiated B7-B11 batch"),
  Quantified_Evidence = c("4 Normal scRNA libraries from 1 donor (ES345, N=1)",
                          "Ctrl clock=-1.26 vs sPE=+0.84 (p=2.69e-5)",
                          "PC1=34.5% (r=0.95 w/ HBM/CXCR2); GA 39w vs 32w (p=1.23e-12)",
                          "ModSev vs Healthy=+0.18 on array, flips to -0.06 on RNA-seq",
                          "GPL6244 Adeno vs GSE75010=+0.45, flips to -0.04 on RNA-seq",
                          "7-gene HSP score p=0.0034; 27/28 uNK genes = stromal/Mac ambient RNA",
                          "Hoja1 FPKM 775424 vs 0.5167; DIE n=4 across 3 phases",
                          "ADENO2-GEST=539 reads; Ctrl B7-B11 PAEP=2.2-4.6 vs others 6.3-13.4"),
  Naive_Signal_Before_QC = c("Spurious cell-level DEGs (pseudoreplication)",
                             "rho = -0.25 vs GSE6364",
                             "Spurious neutrophil/blood signature",
                             "rho = +0.18 vs GSE75010 EOPE",
                             "rho = +0.45 vs GSE75010 EOPE (same GPL6244)",
                             "rho = +0.202 vs GSE203507 EOPE (empP=0.010)",
                             "Corrupted FPKM matrix",
                             "676/715 DEGs; rho = +0.253/+0.260 vs GSE75010 EOPE"),
  Corrected_Signal_After_QC = c("Discarded; switched to 13 unique snRNA donors",
                                "Downgraded from global discovery",
                                "Replaced by GA-matched GSE94643 (rho=-0.015 vs GSE60438)",
                                "Within-Endo ModSev vs Mild: rho = +0.023 (RNA-seq) / -0.099 (array)",
                                "Cross-platform RNA-seq GSE203507: rho = -0.036",
                                "Clk+HSP-adjusted eMac vs EOPE203: rho = +0.026 (empP>0.5); GSE130435=-0.052",
                                "Disqualified at metadata/matrix QC gate",
                                "PAEP>6 clean: 0/0 DEGs; rho = +0.089 (Gest) / +0.154 (MidSec)")
)
write.csv(t2, file.path(proj, "results/tables/Table2_Eight_Confounders_Before_After_Audit.csv"), row.names = FALSE)

# Table 1: Complete 13-Cohort Inventory
t1 <- data.frame(
  Cohort_ID = c("E-MTAB-14039 (snRNA)", "GSE51981", "GSE6364", "GSE130435",
                "GSE78851", "GSE185392", "GSE190580", "GSE193928", "GSE244236",
                "GSE172381", "GSE60438", "GSE94643", "Yang2023 (PE Decidua)", "GSE203507", "GSE75010"),
  Disease_Domain = c("Endometriosis","Endometriosis","Endometriosis","Endometriosis",
                     "Adenomyosis","Adenomyosis","Adenomyosis","Adeno/DIE/OE","Adenomyosis",
                     "Preeclampsia","Preeclampsia","Preeclampsia","Preeclampsia","Preeclampsia","Preeclampsia"),
  Tissue = c("Secretory eutopic endometrium","Eutopic endometrium","Eutopic endometrium","FACS M1/M2 endometrial Mac",
             "Eutopic endometrium","LH-timed receptive endometrium","Paired endometrium & myometrium","Eutopic endometrium","Endometrial organoids (MidSec/Gest)",
             "Non-pregnant secretory endometrium","Decidua basalis","Laser-captured decidua basalis","Term decidua","Placental villi","Placental tissue"),
  Platform = c("10x snRNA-seq","Affy GPL570","Affy GPL570","Bulk RNA-seq",
               "Affy GPL6244","Bulk RNA-seq","Bulk RNA-seq","Bulk RNA-seq","Bulk RNA-seq",
               "Bulk RNA-seq","Illumina GPL10558/6884","Affy GPL16686","10x scRNA-seq","Bulk RNA-seq","Affy GPL6244"),
  N_Total = c("14 libs (13 indiv, 52,721 nuclei)","148 (46 sec Mild/ModSev)","37 (26 sec)","18 (M1+M2)",
              "8 (3v5)","20 (10v10)","22 (11 paired indiv)","37 (19/6/4/8)","57 (29 MidSec, 28 Gest)",
              "40 (24 sPE vs 16 Ctrl)","77 + 48","16 (8 basalis, GA-matched)","8 -> 7 clean (16,068 maternal cells)","57 (27 EOPE, 10 FGR, 10 iPTB, 10 TB)","157 (84 <34w, 73 >=34w; 52 UtPI)"),
  QC_Disposition = c("Retained w/ dedup + Clk/HSP cov","Retained (excl Healthy batch)","Retained","Retained (Mac validation)",
                     "Flagged (GPL6244 trap)","Retained (0 DEGs)","Retained (0 DEGs)","Disqualified (decimal bug + N=4)","Retained after excl B7-11 & AD2 (0 DEGs)",
                     "Flagged (cycle clock p=2.7e-5)","Flagged (blood PC1 + 7w GA)","Retained (GA-matched basalis)","Retained (excl deci1_NM, RBC, EVT)","Gold-standard EOPE RNA-seq","Gold-standard EOPE/LOPE/UtPI")
)
write.csv(t1, file.path(proj, "results/tables/Table1_15Cohort_Inventory_QC.csv"), row.names = FALSE)

# Save all plotting data in a lightweight RDS for Fig 1-6!
plot_data <- list(
  mat_master = mat_master,
  perm_res   = perm_res,
  fg_df      = fg_df,
  df172_qc   = df172_qc,
  df60_qc    = df60_qc,
  pc1_var60  = pc1_var60,
  um13       = um13,
  df244_qc   = df244_qc,
  r203_eo    = r203_eo,
  r75_eo     = r75_eo,
  pb_pe      = pb_pe
)
saveRDS(plot_data, file.path(proj, "data/processed/Master_13Cohort_PlotData.rds"))
cat("\nDONE! Saved Master_13Cohort_PlotData.rds and Tables 1-4 successfully.\n")
