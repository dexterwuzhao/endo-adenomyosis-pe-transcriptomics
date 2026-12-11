# 03c_qc_ischemia_dedup_audit.R
# Purpose: Brutally honest QC audit of the 14-sample E-MTAB-14039 signal:
#   1. Deduplicate FX1158 + FX1223 (same Characteristics[individual] = FX1223 in SDRF!) -> 13 unique individuals (6 Normal vs 7 Endo)
#   2. Check donor-by-donor expression of hypoxia/glycolysis/immediate-early stress genes (DUSP1, JUNB, FOS, HSPA1A, LDHA, SLC16A3, SDC4, CD63, FLT1, HILPDA)
#   3. Test FX-only individuals (excluding EX0366/EX0277/EX0789) and leave-top-1/2-Endo-out to rule out surgical warm-ischemia or center/prefix confounders
#   4. Check independent bulk Endometriosis replication: GSE51981 (ModSev vs Mild within Endo) & GSE6364 (Secretory Endo vs Normal)
#   5. Check ALL 25 secretory snRNA donors in SDRF (how many unique FX vs EX individuals exist!)

set.seed(20261211)
suppressPackageStartupMessages({
  library(Seurat)
  library(edgeR)
  library(limma)
  library(Matrix)
  library(GEOquery)
  library(hgu133plus2.db)
  library(AnnotationDbi)
})

proj <- Sys.getenv("ENDO_PE_PROJ", unset = ".")
seu <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_annotated.rds"))
d203 <- readRDS(file.path(proj, "data/processed/GSE203507_clean.rds"))
d51  <- readRDS(file.path(proj, "data/processed/GSE51981_clean.rds"))
pb_endo <- readRDS(file.path(proj, "data/processed/E_MTAB_14039_14donors_pseudobulk_DE.rds"))
sdrf <- read.delim(file.path(proj, "data/raw/E-MTAB-14039.sdrf.txt"), check.names = FALSE)
mf   <- read.csv(file.path(proj, "data/raw/E-MTAB-14039_secretory_snRNA_manifest.csv"))

# 0. Check ALL 25 secretory snRNA samples in manifest vs true Characteristics[individual] in SDRF!
sdrf_u <- sdrf[!duplicated(sdrf[["Source Name"]]), ]
m25 <- mf
s25 <- match(m25$sample_id, sdrf_u[["Source Name"]])
m25$true_indiv <- sdrf_u[["Characteristics[individual]"]][s25]
m25$prefix <- substr(m25$true_indiv, 1, 2)
cat("=== ALL 25 MANIFEST SAMPLES: TRUE INDIVIDUAL x PREFIX x DISEASE ===\n")
print(table(m25$disease, m25$prefix))
cat("Unique individuals by disease x prefix:\n")
u25 <- m25[!duplicated(m25$true_indiv), ]
print(table(u25$disease, u25$prefix))
dup_ind <- names(which(table(m25$true_indiv) > 1))
if (length(dup_ind) > 0) {
  cat("Duplicate individuals in manifest:\n")
  print(m25[m25$true_indiv %in% dup_ind, c("sample_id","donor_id","true_indiv","disease","cycle_stage_fine")])
}

# 1. Macrophage donor-by-donor logCPM profile for hypoxia / glycolysis / IE stress
md <- seu@meta.data
counts_mat <- LayerData(seu, assay = "RNA", layer = "counts")
idx <- which(md$lineage == "Macrophage")
sub_md <- md[idx, ]
dons <- sort(unique(sub_md$donor_id))
pb_mac <- sapply(dons, function(d) Matrix::rowSums(counts_mat[, rownames(sub_md)[sub_md$donor_id == d], drop = FALSE]))
pb_mac <- pb_mac[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(pb_mac)), ]
y <- normLibSizes(DGEList(counts = pb_mac))
lc <- cpm(y, log = TRUE, prior.count = 2)

dm <- unique(md[, c("donor_id", "disease", "cycle_stage_fine")])
rownames(dm) <- dm$donor_id; dm <- dm[dons, ]
m_idx <- match(dm$donor_id, mf$donor_id)
dm$sample_id  <- mf$sample_id[m_idx]
dm$library_id <- mf$library_id[m_idx]
dm$true_indiv <- sdrf_u[["Characteristics[individual]"]][match(dm$sample_id, sdrf_u[["Source Name"]])]
dm$prefix     <- substr(dm$true_indiv, 1, 2)

hyp_g <- intersect(c("LDHA","SLC16A3","SDC4","DUSP1","JUNB","CD63","FLT1","HILPDA","ANKRD37","TREM1"), rownames(lc))
ies_g <- intersect(c("FOS","FOSB","JUN","JUNB","DUSP1","HSPA1A","HSPA1B","HSP90AA1"), rownames(lc))
dm$hyp_z <- round(colMeans(t(scale(t(lc[hyp_g, ])))), 3)
dm$ies_z <- round(colMeans(t(scale(t(lc[ies_g, ])))), 3)

# Also compute Stromal_Decid hypoxia z-score per donor to see if the EXACT SAME donors are hypoxic in BOTH lineages!
idx_s <- which(md$lineage == "Stromal_Decid")
sub_ms <- md[idx_s, ]
pb_str <- sapply(dons, function(d) Matrix::rowSums(counts_mat[, rownames(sub_ms)[sub_ms$donor_id == d], drop = FALSE]))
pb_str <- pb_str[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(pb_str)), ]
lc_str <- cpm(normLibSizes(DGEList(counts = pb_str)), log = TRUE, prior.count = 2)
hyp_s  <- intersect(c("LDHA","TPI1","NDRG1","DUSP1","JUNB","BHLHE40","ANKRD37","HILPDA","GAPDH"), rownames(lc_str))
dm$str_hyp_z <- round(colMeans(t(scale(t(lc_str[hyp_s, ])))), 3)
dm$n_mac <- as.integer(table(sub_md$donor_id)[dons])

ord <- order(dm$disease, dm$hyp_z)
cat("\n=== MACROPHAGE & STROMAL DONOR-BY-DONOR HYPOXIA / STRESS AUDIT ===\n")
print(dm[ord, c("donor_id","true_indiv","prefix","library_id","disease","cycle_stage_fine","n_mac","hyp_z","ies_z","str_hyp_z")], row.names = FALSE)
cat(sprintf("\nCorrelation between Macrophage hyp_z and Stromal hyp_z across 14 samples: r = %.3f (p = %.4g)\n",
    cor(dm$hyp_z, dm$str_hyp_z), cor.test(dm$hyp_z, dm$str_hyp_z)$p.value))
cat(sprintf("Correlation between Macrophage hyp_z and IE-stress/HSP z across 14 samples: r = %.3f (p = %.4g)\n",
    cor(dm$hyp_z, dm$ies_z), cor.test(dm$hyp_z, dm$ies_z)$p.value))

cat("\n=== PER-DONOR logCPM OF KEY GENES IN MACROPHAGE ===\n")
g_show <- intersect(c("LDHA","SLC16A3","SDC4","CD63","DUSP1","JUNB","FOS","HSPA1A","FLT1","HILPDA","MIF","TREM1"), rownames(lc))
print(round(t(lc[g_show, ord]), 2))

# 2. SENSITIVITY TESTS against GSE203507 EOPE (GA + sex adjusted)
s203 <- d203$pheno$clinical.group.ch1 %in% c("EOPE","EOPE+FGR","iPTB")
p203 <- d203$pheno[s203, ]; p203$grp <- factor(ifelse(p203$clinical.group.ch1=="iPTB","Ctrl","Case"), levels=c("Ctrl","Case"))
p203$sex <- factor(p203[["assigned.neonatal_sex.ch1"]])
y203 <- normLibSizes(DGEList(counts=d203$counts[, s203])[filterByExpr(DGEList(counts=d203$counts[, s203]), group=p203$grp), , keep.lib.sizes=FALSE])
des203 <- model.matrix(~ ga + sex + grp, p203)
r203 <- topTags(glmQLFTest(glmQLFit(estimateDisp(y203, des203), des203), coef="grpCase"), n=Inf)$table

run_mac_sens <- function(label, keep_indivs) {
  smd <- md[idx, ]
  smd$true_indiv <- dm[smd$donor_id, "true_indiv"]
  smd <- smd[smd$true_indiv %in% keep_indivs, ]
  uids <- sort(unique(smd$true_indiv))
  mat <- sapply(uids, function(u) Matrix::rowSums(counts_mat[, rownames(smd)[smd$true_indiv==u], drop=FALSE]))
  mat <- mat[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(mat)), ]
  um <- dm[match(uids, dm$true_indiv), c("true_indiv","disease","cycle_stage_fine")]
  rownames(um) <- um$true_indiv
  um$disease <- factor(um$disease, levels=c("Normal","Endo"))
  um$cycle_f <- factor(um$cycle_stage_fine)
  y1 <- DGEList(counts=mat, group=um$disease)
  y1 <- y1[filterByExpr(y1, group=um$disease, min.count=5), , keep.lib.sizes=FALSE]
  y1 <- normLibSizes(y1)
  des <- if (length(unique(um$cycle_f)) > 1) model.matrix(~ cycle_f + disease, um) else model.matrix(~ disease, um)
  res <- topTags(glmQLFTest(glmQLFit(estimateDisp(y1, des), des), coef="diseaseEndo"), n=Inf)$table
  cm <- intersect(rownames(res), rownames(r203))
  rho <- cor(res[cm,"logFC"], r203[cm,"logFC"], method="spearman")
  cat(sprintf("%-40s | N=%d vs %d | rho203=%+.4f | LDHA=%+.2f(%.3f) | SDC4=%+.2f(%.3f) | CD63=%+.2f(%.3f) | DUSP1=%+.2f(%.3f)\n",
      label, sum(um$disease=="Normal"), sum(um$disease=="Endo"), rho,
      res["LDHA","logFC"], res["LDHA","PValue"],
      res["SDC4","logFC"], res["SDC4","PValue"],
      res["CD63","logFC"], res["CD63","PValue"],
      res["DUSP1","logFC"], res["DUSP1","PValue"]))
  invisible(res)
}

cat("\n=== MACROPHAGE SENSITIVITY AUDIT ===\n")
u_all <- unique(dm$true_indiv)
u_fx  <- unique(dm$true_indiv[dm$prefix == "FX"])
endo_by_hyp <- dm$true_indiv[dm$disease == "Endo"][order(dm$hyp_z[dm$disease == "Endo"], decreasing = TRUE)]
endo_by_hyp <- unique(endo_by_hyp)
r_13  <- run_mac_sens("A. 13 Unique Indivs (dedup FX1223)", u_all)
r_fx  <- run_mac_sens("B. FX-only Indivs (excl EX prefix)", u_fx)
r_lo1 <- run_mac_sens(paste0("C. Excl top-1 Endo (", endo_by_hyp[1], ")"), setdiff(u_all, endo_by_hyp[1]))
r_lo2 <- run_mac_sens(paste0("D. Excl top-2 Endo (", paste(endo_by_hyp[1:2], collapse=","), ")"), setdiff(u_all, endo_by_hyp[1:2]))

# 3. Bulk Endometriosis replication (GSE51981 ModSev vs Mild & GSE6364 Sec)
k51 <- d51$pheno$severity %in% c("Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51 <- d51$pheno[k51, ]
p51$sev <- factor(p51$severity, levels = c("Minimal/Mild", "Moderate/Severe"))
p51$ph  <- factor(p51$phase)
r51_sev <- topTable(eBayes(lmFit(d51$expr[, k51], model.matrix(~ ph + sev, p51))), coef = "sevModerate/Severe", number = Inf)

# Also check GSE51981 All Secretory Endo vs Uterine Pathology (both collected at UCSF surgery!)
k51u <- d51$pheno$severity %in% c("Uterine Pelvic Pathology", "Minimal/Mild", "Moderate/Severe") & grepl("Secretory", d51$pheno$phase)
p51u <- d51$pheno[k51u, ]
p51u$grp <- factor(ifelse(p51u$severity == "Uterine Pelvic Pathology", "Ctrl_UP", "Endo"), levels = c("Ctrl_UP", "Endo"))
p51u$ph  <- factor(p51u$phase)
r51_up <- topTable(eBayes(lmFit(d51$expr[, k51u], model.matrix(~ ph + grp, p51u))), coef = "grpEndo", number = Inf)

g63 <- getGEO(filename = file.path(proj, "data/raw/GSE6364/GSE6364_series_matrix.txt.gz"), getGPL = FALSE)
ex63 <- SummarizedExperiment::assay(g63); ph63 <- as.data.frame(SummarizedExperiment::colData(g63))
sym63 <- mapIds(hgu133plus2.db, keys = rownames(ex63), column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
ok63 <- !is.na(sym63); ex63 <- ex63[ok63, ]; sym63 <- sym63[ok63]
ord63 <- order(rowMeans(ex63), decreasing = TRUE); ex63 <- ex63[ord63, ]; sym63 <- sym63[ord63]
kdup <- !duplicated(sym63); ex63 <- log2(pmax(ex63[kdup, ], 1)); rownames(ex63) <- sym63[kdup]
txt63 <- apply(ph63[, intersect(c("title","source_name_ch1","characteristics_ch1","characteristics_ch1.1","description"), colnames(ph63)), drop=FALSE], 1, paste, collapse=" ")
dis63 <- ifelse(grepl("Endometriosis", txt63, ignore.case = TRUE), "Endo", "Normal")
cyc63 <- ifelse(grepl("Mid", txt63, ignore.case = TRUE), "MidSec",
         ifelse(grepl("Early", txt63, ignore.case = TRUE), "EarlySec", "Prolif"))
cat("\n=== GSE6364 design ===\n"); print(table(dis63, cyc63))
k63 <- cyc63 %in% c("EarlySec", "MidSec")
r63_sec <- topTable(eBayes(lmFit(ex63[, k63], model.matrix(~ factor(cyc63[k63]) + factor(dis63[k63], levels = c("Normal", "Endo"))))), coef = 3, number = Inf)

# 4. CHECK: Is GSE203507 EOPE enriched for Heat-Shock/IE-stress (HSPA1A, FOS, JUN) OR specifically Hypoxia/Glycolysis?
cat("\n=== CHECK HEAT-SHOCK/IE-STRESS vs HYPOXIA/GLYCOLYSIS IN GSE203507 EOPE ===\n")
chk_stress <- c("HSPA1A","HSPA1B","HSP90AA1","FOS","FOSB","JUN","JUNB","DUSP1","EGR1","LDHA","SLC16A3","SDC4","CD63","FLT1","HILPDA","ANKRD37","TREM1","NDRG1","MIF","BHLHE40")
chk_stress <- intersect(chk_stress, rownames(r203))
st_tab <- data.frame(
  gene = chk_stress,
  Mac13_lfc = round(r_13[chk_stress,"logFC"], 3),
  Mac13_p   = round(r_13[chk_stress,"PValue"], 4),
  EOPE203_lfc = round(r203[chk_stress,"logFC"], 3),
  EOPE203_FDR = signif(r203[chk_stress,"FDR"], 3)
)
print(st_tab, row.names = FALSE)

# Also test Macrophage <-> EOPE203 correlation AFTER regressing out per-donor HSPA1A/FOS/FOSB/HSP90AA1 dissociation/stress score!!
cat("\n=== ULTIMATE STRESS-CONTROLLED TEST: Macrophage DE adjusting for cycle_f + HSP/FOS stress score! ===\n")
smd <- md[idx, ]
smd$true_indiv <- dm[smd$donor_id, "true_indiv"]
uids <- sort(unique(smd$true_indiv))
mat13 <- sapply(uids, function(u) Matrix::rowSums(counts_mat[, rownames(smd)[smd$true_indiv==u], drop=FALSE]))
mat13 <- mat13[!grepl("^MT-|^RP[SL]|^HB[ABDEGMQZ]", rownames(mat13)), ]
um13 <- dm[match(uids, dm$true_indiv), c("true_indiv","disease","cycle_stage_fine")]
rownames(um13) <- um13$true_indiv
um13$disease <- factor(um13$disease, levels=c("Normal","Endo"))
um13$cycle_f <- factor(um13$cycle_stage_fine)
lc13 <- cpm(normLibSizes(DGEList(counts=mat13)), log=TRUE, prior.count=2)
hsp_only <- intersect(c("HSPA1A","HSPA1B","HSP90AA1","HSP90AB1","HSPA8","DNAJB1","HSPH1"), rownames(lc13))
um13$hsp_score <- colMeans(t(scale(t(lc13[hsp_only, ]))))
cat(sprintf("HSP-only score (7 heat-shock genes) Endo vs Normal t-test p = %.4f (mean Norm=%.2f, Endo=%.2f)\n",
    t.test(hsp_score ~ disease, um13)$p.value, mean(um13$hsp_score[um13$disease=="Normal"]), mean(um13$hsp_score[um13$disease=="Endo"])))
y13 <- DGEList(counts=mat13, group=um13$disease)
y13 <- y13[filterByExpr(y13, group=um13$disease, min.count=5), , keep.lib.sizes=FALSE]
y13 <- normLibSizes(y13)
des_hsp <- model.matrix(~ cycle_f + hsp_score + disease, um13)
r13_hsp <- topTags(glmQLFTest(glmQLFit(estimateDisp(y13, des_hsp), des_hsp), coef="diseaseEndo"), n=Inf)$table
cm_h <- intersect(rownames(r13_hsp), rownames(r203))
cat(sprintf("After adjusting for ~ cycle_f + hsp_score + disease: rho_EOPE203 = %+.4f\n",
    cor(r13_hsp[cm_h,"logFC"], r203[cm_h,"logFC"], method="spearman")))
print(round(r13_hsp[intersect(c("LDHA","SLC16A3","SDC4","CD63","FLT1","HILPDA","ANKRD37","TREM1","DUSP1","JUNB","MIF","KLF4"), rownames(r13_hsp)), c("logFC","PValue","FDR")], 4))

cat("\n=== BULK ENDOMETRIOSIS REPLICATION OF E-MTAB-14039 LINEAGES ===\n")
for (lin in c("Macrophage", "Stromal_Decid", "Stromal_All", "Glandular_Epi", "Endothelial", "uNK")) {
  er <- pb_endo[[lin]]
  cm51 <- intersect(rownames(er), rownames(r51_sev))
  cm63 <- intersect(rownames(er), rownames(r63_sec))
  cat(sprintf("%-15s | GSE51981(ModSev vs Mild, n=%d) rho=%+.4f | GSE51981(Endo vs UP, n=%d) rho=%+.4f | GSE6364(Sec, n=%d) rho=%+.4f\n",
      lin, sum(k51), cor(er[cm51,"logFC"], r51_sev[cm51,"logFC"], method="spearman"),
      sum(k51u), cor(er[cm51,"logFC"], r51_up[cm51,"logFC"], method="spearman"),
      sum(k63), cor(er[cm63,"logFC"], r63_sec[cm63,"logFC"], method="spearman")))
}

genes_chk <- c("CD63","AK4","ANKRD37","FLT1","JUNB","DUSP1","LDHA","SLC16A3","ARRDC3","SDC4","HILPDA","TREM1","GAPDH","SLC2A3","PRDX6","MIF","KLF4","BHLHE40","NDRG1","TPI1","ST6GAL1","SPON1")
tab <- data.frame(
  gene = genes_chk,
  Mac13_lfc = round(r_13[genes_chk,"logFC"], 3),
  Mac13_p   = round(r_13[genes_chk,"PValue"], 4),
  G51_sev_lfc = round(r51_sev[genes_chk,"logFC"], 3),
  G51_sev_p   = round(r51_sev[genes_chk,"P.Value"], 4),
  G51_up_lfc  = round(r51_up[genes_chk,"logFC"], 3),
  G63_sec_lfc = round(r63_sec[genes_chk,"logFC"], 3),
  G63_sec_p   = round(r63_sec[genes_chk,"P.Value"], 4)
)
cat("\n=== CANDIDATE GENE REPLICATION IN INDEPENDENT BULK ENDOMETRIOSIS ===\n")
print(tab, row.names = FALSE)
