###############################################################################
# 08_rppa_protein.R  - TCGA RPPA (same TCGA cohort; antibody panel)
# Fixes vs original 02 script:
#  * metastatic (06) samples excluded; female, non-FFPE; one per patient/group
#  * antibody-level analysis (no averaging), phospho/modified antibodies kept
#    separate from total-protein antibodies
#  * explicit antibody -> HGNC gene mapping table (exact symbol, curated
#    dictionary, unique alias); ambiguous targets (e.g. AKT, pan-family) left
#    unmapped instead of being force-matched by name
#  * paired tumour-normal sensitivity model
#  * within-tumour RNA-protein Spearman correlation in the SAME patients
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(limma); library(AnnotationDbi); library(org.Hs.eg.db) })

src <- file.path(ORIG_RDS, "brca_rppa.rds"); if (!file.exists(src)) src <- file.path(RDS, "brca_rppa_gdc.rds")
if (!file.exists(src)) {
  suppressPackageStartupMessages(library(TCGAbiolinks))
  q <- GDCquery(project = "TCGA-BRCA", data.category = "Proteome Profiling", data.type = "Protein Expression Quantification")
  GDCdownload(q, method = "api", files.per.chunk = 20, directory = file.path(PROJ, "GDCdata"))
  saveRDS(GDCprepare(q, directory = file.path(PROJ, "GDCdata")), src)
}
x <- as.data.table(readRDS(src))
sm <- names(x)[-(1:5)]
M <- as.matrix(x[, ..sm]); rownames(M) <- x$peptide_target

## antibody -> gene ----------------------------------------------------------------
manual <- c("1433BETA" = "YWHAB", "1433EPSILON" = "YWHAE", "1433ZETA" = "YWHAZ", "4EBP1" = "EIF4EBP1",
  "53BP1" = "TP53BP1", "ACC1" = "ACACA", "ALPHACATENIN" = "CTNNA1", "BETACATENIN" = "CTNNB1",
  "BCLXL" = "BCL2L1", "BECLIN" = "BECN1", "ANNEXIN1" = "ANXA1", "ANNEXINVII" = "ANXA7", "AKT2" = "AKT2",
  "ATP5A" = "ATP5F1A", "ATP5H" = "ATP5PD", "ERALPHA" = "ESR1", "PR" = "PGR", "HER2" = "ERBB2", "HER3" = "ERBB3",
  "ECADHERIN" = "CDH1", "NCADHERIN" = "CDH2", "CYCLINB1" = "CCNB1", "CYCLIND1" = "CCND1", "CYCLINE1" = "CCNE1",
  "CYCLINE2" = "CCNE2", "P53" = "TP53", "P27" = "CDKN1B", "P21" = "CDKN1A", "P16INK4A" = "CDKN2A", "CAVEOLIN1" = "CAV1",
  "CLAUDIN7" = "CLDN7", "COLLAGENVI" = "COL6A1", "FIBRONECTIN" = "FN1", "ACECS1" = "ACSS2", "AURORAB" = "AURKB",
  "AURORAA" = "AURKA", "B7H3" = "CD276", "B7H4" = "VTCN1", "BAP1C4" = "BAP1", "PCADHERIN" = "CDH3", "PAI1" = "SERPINE1",
  "PCNA" = "PCNA", "RAD51" = "RAD51", "SMAD4" = "SMAD4", "TRANSGLUTAMINASE" = "TGM2", "VIMENTIN" = "VIM",
  "TUBERIN" = "TSC2", "SYK" = "SYK", "STATHMIN" = "STMN1", "SNAIL" = "SNAI1", "SLUG" = "SNAI2", "XBP1" = "XBP1",
  "GAPDH" = "GAPDH", "MYH11" = "MYH11", "RAB25" = "RAB25", "INPP4B" = "INPP4B", "PDK1" = "PDPK1", "PDHK1" = "PDK1", "PDH" = "PDHA1", "IGFRB" = "IGF1R", "PTEN" = "PTEN",
  "ADAR1" = "ADAR", "BRCA2" = "BRCA2", "CHK1" = "CHEK1", "CHK2" = "CHEK2", "MRE11" = "MRE11", "NF2" = "NF2",
  "GSK3B" = "GSK3B", "STAT3" = "STAT3", "PORIN" = "VDAC1", "HSP70" = "HSPA1A", "HSP27" = "HSPB1", "TFRC" = "TFRC",
  "LCK" = "LCK", "BIM" = "BCL2L11", "BID" = "BID", "BAK" = "BAK1", "BAX" = "BAX", "BCL2" = "BCL2", "ARAF" = "ARAF",
  "CRAF" = "RAF1", "BRAF" = "BRAF", "MEK1" = "MAP2K1", "NOTCH1" = "NOTCH1", "MTOR" = "MTOR", "PKCALPHA" = "PRKCA",
  "PKCDELTA" = "PRKCD", "PRAS40" = "AKT1S1", "RICTOR" = "RICTOR", "RAPTOR" = "RPTOR", "GATA3" = "GATA3",
  "FOXM1" = "FOXM1", "FASN" = "FASN", "IGFBP2" = "IGFBP2", "EGFR" = "EGFR", "AR" = "AR", "CMYC" = "MYC",
  "TIGAR" = "TIGAR", "PEA15" = "PEA15", "RB" = "RB1", "SRC" = "SRC", "YAP" = "YAP1", "TAZ" = "WWTR1",
  "AMPKALPHA" = NA, "AKT" = NA, "S6" = "RPS6", "ERK2" = "MAPK1", "MAPK" = NA, "P38" = NA, "JNK" = NA,
  "AXL" = "AXL", "ATM" = "ATM", "ATR" = "ATR", "ATRX" = "ATRX", "ARID1A" = "ARID1A", "ASNS" = "ASNS", "ACSL1" = "ACSL1",
  "ACVRL1" = "ACVRL1", "ALKBH5" = "ALKBH5")

manual <- c(manual, "CASPASE3" = "CASP3", "CASPASE8" = "CASP8", "CASPASE9" = "CASP9", "CMET" = "MET", "CKIT" = "KIT",
  "COX2" = "PTGS2", "CYCLIND3" = "CCND3", "ENOLASE1" = "ENO1", "ENOLASE2" = "ENO2", "ERRALPHA" = "ESRRA", "HIF1ALPHA" = "HIF1A",
  "JAGGED1" = "JAG1", "KAP1" = "TRIM28", "MCT4" = "SLC16A3", "NRF2" = "NFE2L2", "P63" = "TP63", "P70S6K1" = "RPS6KB1",
  "PAXILLIN" = "PXN", "PI3KP110ALPHA" = "PIK3CA", "PI3KP110B" = "PIK3CB", "PI3KP85" = "PIK3R1", "PLCGAMMA1" = "PLCG1",
  "RIP" = "RIPK1", "RIP3" = "RIPK3", "STAT5ALPHA" = "STAT5A", "VINCULIN" = "VCL", "CALNEXIN" = "CANX", "BACTIN" = "ACTB",
  "BIPGRP78" = "HSPA5", "CONNEXIN43" = "GJA1", "DRP1" = "DNM1L", "GLUTAMINASE" = "GLS", "GRANZYMEB" = "GZMB",
  "HEXOKINASEI" = "HK1", "HEXOKINASEII" = "HK2", "MITOFUSIN1" = "MFN1", "MITOFUSIN2" = "MFN2", "MYOSINIIA" = "MYH9",
  "NAPSINA" = "NAPSA", "GLUCOCORTICOIDRECEPTOR" = "NR3C1", "CD20" = "MS4A1", "CYCLOPHILINF" = "PPIF", "DNALIGASEIV" = "LIG4",
  "DNAPOLG" = "POLG", "PATCHED" = "PTCH1", "PKAA" = "PRKACA", "SIRPALPHA" = "SIRPA", "MELANA" = "MLANA", "MELANOMAGP100" = "PMEL",
  "HEREGULIN" = "NRG1", "FGFBASIC" = "FGF2", "MIG6" = "ERRFI1", "IRB" = "INSR", "CABL" = "ABL1", "EMA" = "MUC1", "P38A" = "MAPK14",
  "HLADQA1" = "HLA-DQA1", "MTCO1" = "MT-CO1",
  "CIAP" = NA, "P90RSK" = NA, "P38MAPK" = NA, "P4442MAPK" = NA, "GSK3ALPHABETA" = NA, "LC3AB" = NA, "RAB11" = NA)
targets <- x$peptide_target
modified <- grepl("_p[STY]|_ac|_me|ACETYL|CLEAVED", targets, ignore.case = TRUE)
base <- toupper(gsub("[-_ .]", "", sub("_(p[STY]|ac|me).*$", "", targets)))
sym_all <- keys(org.Hs.eg.db, "SYMBOL")
gene <- rep(NA_character_, length(targets)); how <- rep("unmapped", length(targets))
inman <- base %in% names(manual)
gene[inman] <- manual[base[inman]]; how[inman] <- ifelse(is.na(gene[inman]), "ambiguous (curated)", "curated")
ex <- !inman & base %in% sym_all; gene[ex] <- base[ex]; how[ex] <- "exact symbol"
rest <- which(!inman & !ex)
if (length(rest)) {
  al <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(base[rest]), keytype = "ALIAS", columns = "SYMBOL"))
  al <- as.data.table(al)[!is.na(SYMBOL)][, if (uniqueN(SYMBOL) == 1) .SD[1], by = ALIAS]
  hit <- rest[base[rest] %in% al$ALIAS]
  gene[hit] <- al$SYMBOL[match(base[hit], al$ALIAS)]; how[hit] <- "unique alias"
}
amap <- data.table(antibody = targets, AGID = x$AGID, set_id = x$set_id, modified, base_name = base, gene, mapping = how)
write_tab(amap, "rppa_antibody_gene_mapping.csv")
log_msg("antibodies:", nrow(amap), "| mapped:", sum(!is.na(amap$gene)), "| total-protein mapped:", sum(!is.na(amap$gene) & !amap$modified))

## samples ----------------------------------------------------------------------------
rs <- fread(file.path(TAB, "rna_all_samples_annotated.csv"))
pat <- unique(rs[, .(patient, sex)])
sd <- data.table(sample = sm, patient = patient_id(sm), group = group_of(sm))
sd[, sex := pat$sex[match(patient, pat$patient)]]
n0 <- nrow(sd)
sd <- sd[!is.na(group) & sex %in% "female"]
po <- pick_one(sd$sample); sd <- sd[sample %in% po$barcode[po$keep]]
log_msg("RPPA samples:", n0, "->", nrow(sd), "(tumour", sum(sd$group == "Tumor"), ", normal", sum(sd$group == "Normal"), ")")
M <- M[, sd$sample]
okab <- rowMeans(is.na(M)) <= 0.2
M <- M[okab, ]; amap2 <- amap[okab]

fitit <- function(Mx, design, coef) {
  tt <- topTable(eBayes(lmFit(Mx, design), robust = TRUE), coef = coef, number = Inf, sort.by = "none", confint = TRUE)
  data.table(antibody = rownames(tt), logFC = tt$logFC, CI_L = tt$CI.L, CI_R = tt$CI.R, pvalue = tt$P.Value, padj = tt$adj.P.Val)
}
dF <- model.matrix(~ factor(group, levels = c("Normal", "Tumor")), sd)
full <- fitit(M, dF, 2)
pairs <- intersect(sd[group == "Tumor", patient], sd[group == "Normal", patient])
spp <- sd[patient %in% pairs]
dP <- model.matrix(~ factor(patient) + factor(group, levels = c("Normal", "Tumor")), spp)
paired <- fitit(M[, spp$sample], dP, ncol(dP))
rp <- merge(full, paired, by = "antibody", suffixes = c("_full", "_paired"))
rp <- merge(amap2[, .(antibody, gene, modified, mapping)], rp, by = "antibody")

## within-tumour RNA-protein correlation, same patients -------------------------------
rna <- readRDS(file.path(RDS, "rna_all_counts.rds")); co <- readRDS(file.path(RDS, "cohorts.rds"))
st <- co$rna[group == "Tumor"]
tum <- sd[group == "Tumor" & patient %in% st$patient]
cnt <- rna$counts[, st$barcode[match(tum$patient, st$patient)]]
cnt <- cnt[rowSums(cnt >= 10) >= 0.1 * ncol(cnt), ]
E <- log2(sweep(cnt, 2, DESeq2::estimateSizeFactorsForMatrix(cnt), "/") + 1)
gn <- rna$genes$gene_name[match(rownames(E), rna$genes$gene_id)]
E <- E[order(gn, -rowMeans(E)), ]; gn <- sort(gn); E <- E[!duplicated(gn), ]; rownames(E) <- gn[!duplicated(gn)]
rpc <- rbindlist(lapply(which(!is.na(rp$gene) & !rp$modified & rp$gene %in% rownames(E)), function(i) {
  a <- rp$antibody[i]; y <- M[a, tum$sample]; xx <- E[rp$gene[i], ]
  ok <- is.finite(y) & is.finite(xx)
  ct <- suppressWarnings(cor.test(xx[ok], y[ok], method = "spearman", exact = FALSE))
  data.table(antibody = a, n_rna_protein = sum(ok), rho_rna_protein = unname(ct$estimate), p_rna_protein = ct$p.value)
}))
rpc[, padj_rna_protein := p.adjust(p_rna_protein, "BH")]
rp <- merge(rp, rpc, by = "antibody", all.x = TRUE)
setorder(rp, pvalue_full)
write_tab(rp, "rppa_tumor_vs_normal_and_rna_protein.csv")
summ <- data.table(metric = c("RPPA tumours", "RPPA normals", "paired patients", "antibodies tested",
  "antibodies FDR<0.05 (full)", "antibodies FDR<0.05 (paired)", "mapped total-protein antibodies",
  "RNA-protein pairs tested (total-protein antibodies, same tumours)", "RNA-protein rho>0 & FDR<0.05", "median RNA-protein rho"),
  value = c(sum(sd$group == "Tumor"), sum(sd$group == "Normal"), length(pairs), nrow(rp),
    sum(rp$padj_full < FDR, na.rm = TRUE), sum(rp$padj_paired < FDR, na.rm = TRUE), sum(!is.na(rp$gene) & !rp$modified),
    sum(!is.na(rp$rho_rna_protein)), sum(rp$rho_rna_protein > 0 & rp$padj_rna_protein < FDR, na.rm = TRUE),
    round(median(rp$rho_rna_protein, na.rm = TRUE), 3)))
write_tab(summ, "rppa_summary.csv"); print(summ)
