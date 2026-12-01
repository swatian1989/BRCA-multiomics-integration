###############################################################################
# 21_tnbc_subgroup.R - PRESPECIFIED triple-negative breast cancer (TNBC) analysis
#
# Plan fixed before any TNBC result was examined (2026-12-01); same thresholds
# as the main analysis (FDR < 0.05, |log2FC| >= 1, |delta beta| >= 0.10):
#  1. TNBC = ER-negative and PR-negative by IHC and HER2-negative (IHC negative,
#     or IHC equivocal/indeterminate with FISH negative). Source: TCGA clinical
#     data (cBioPortal brca_tcga). Non-TNBC = ER, PR or HER2 positive.
#  2. TCGA, TNBC tumours vs all normals (full cohort; paired TNBC pairs too few):
#     DESeq2 ~ age + group (RNA); limma ~ age + group on promoter M-values.
#  3. Within patient-matched TNBC tumours: promoter methylation-expression
#     partial Spearman adjusted for purity (CPE) and age.
#  4. TNBC Tier 1 = DE & DM in opposite directions & inverse association.
#  5. Compare with the overall Tier 1 (overlap; TNBC-specific genes) and test
#     whether the within-tumour association differs between TNBC and non-TNBC
#     (Fisher z-test on partial correlations adjusted for purity and age).
#  5b. Composition sensitivity (uses step 20): within-TNBC association adjusted
#     for EpiDISH epithelial + fibroblast fractions and age (immune infiltration
#     is common in TNBC and could drive immune-gene associations).
#  6. Independent replication of TNBC Tier 1 genes:
#     METABRIC ER-/PR-/HER2- tumours (RRBS + expression; partial Spearman
#     adjusted for cellularity and age; enrichment vs background genes) and
#     GSE69914 ER-/PR-/HER2- cancers vs healthy-donor and vs normal-adjacent
#     breast (promoter delta beta direction; binomial test).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(limma); library(BiocParallel) })
register(MulticoreParam(4))
rank_rows <- function(M) t(apply(M, 1, rank, ties.method = "average"))
resid_rows <- function(R, D) { Q <- qr(D); R - t(qr.fitted(Q, t(R))) }
rowcor <- function(A, B) rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2))
pval <- function(r, df) 2 * pt(-abs(r * sqrt(df / pmax(1 - r^2, 1e-12))), df)
toM <- function(b) { b <- pmin(pmax(b, 1e-3), 1 - 1e-3); log2(b / (1 - b)) }

## 1. receptor status -------------------------------------------------------------------------
lc <- fread(file.path(EXT, "cbioportal_brca_tcga_legacy", "data_clinical_patient.txt"), skip = 4)
lc[, her2_neg := IHC_HER2 == "Negative" | (IHC_HER2 %in% c("Equivocal", "Indeterminate", "") & HER2_FISH_STATUS == "Negative")]
lc[, her2_pos := IHC_HER2 == "Positive" | HER2_FISH_STATUS == "Positive"]
lc[, status := fifelse(ER_STATUS_BY_IHC == "Negative" & PR_STATUS_BY_IHC == "Negative" & her2_neg, "TNBC",
               fifelse(ER_STATUS_BY_IHC == "Positive" | PR_STATUS_BY_IHC == "Positive" | her2_pos, "non-TNBC", NA_character_))]
stat <- setNames(lc$status, lc$PATIENT_ID)

co <- readRDS(file.path(RDS, "cohorts.rds")); rs <- co$rna
rs[, receptor := stat[patient]]
log_msg("TCGA RNA tumours: TNBC", sum(rs$group == "Tumor" & rs$receptor %in% "TNBC"), "| non-TNBC", sum(rs$group == "Tumor" & rs$receptor %in% "non-TNBC"),
        "| PAM50 basal among TNBC", sum(rs$group == "Tumor" & rs$receptor %in% "TNBC" & rs$pam50 %in% "Basal"))

## 2a. RNA: TNBC vs normals ----------------------------------------------------------------------
rna <- readRDS(file.path(RDS, "rna_all_counts.rds"))
sr <- rs[(group == "Tumor" & receptor %in% "TNBC") | group == "Normal"][!is.na(age)]
sr[, `:=`(group = factor(group, levels = c("Normal", "Tumor")), age_z = as.numeric(scale(age)))]
cnt <- rna$counts[, sr$barcode]; cnt <- cnt[rowSums(cnt >= 10) >= min(table(sr$group)), ]
dds <- DESeq(DESeqDataSetFromMatrix(cnt, as.data.frame(sr), ~ age_z + group), parallel = TRUE, quiet = TRUE)
rr <- as.data.table(as.data.frame(results(dds, contrast = c("group", "Tumor", "Normal"), alpha = FDR)), keep.rownames = "gene_id")
rr <- merge(rna$genes[, .(gene_id, symbol = gene_name, gene_type)], rr, by = "gene_id")
setorder(rr, symbol, -baseMean); rr <- rr[!duplicated(symbol)]
n_pairs_tnbc <- length(intersect(sr[group == "Tumor", patient], sr[group == "Normal", patient]))
log_msg("TNBC RNA:", sum(sr$group == "Tumor"), "TNBC vs", sum(sr$group == "Normal"), "normals; TNBC with paired normal:", n_pairs_tnbc)

## 2b. promoter methylation: TNBC vs normals -------------------------------------------------------
me <- readRDS(file.path(RDS, "methylation_qc.rds")); prom <- me$promoter; ms <- me$samples; rm(me); invisible(gc())
ms[, `:=`(col = .I, receptor = stat[patient])]
sm <- ms[((group == "Tumor" & receptor %in% "TNBC") | group == "Normal") & !is.na(age)]
dM <- model.matrix(~ scale(age) + factor(group, levels = c("Normal", "Tumor")), sm)
fM <- eBayes(lmFit(toM(prom[, sm$col]), dM), robust = TRUE)
mm <- topTable(fM, coef = 3, number = Inf, sort.by = "none")
mm <- data.table(promoter_gene_manifest = rownames(mm), dbeta = rowMeans(prom[rownames(mm), sm[group == "Tumor", col]]) - rowMeans(prom[rownames(mm), sm[group == "Normal", col]]),
                 padj_meth = mm$adj.P.Val)
log_msg("TNBC methylation:", sum(sm$group == "Tumor"), "TNBC vs", sum(sm$group == "Normal"), "normals")

## 3. within-TNBC association -------------------------------------------------------------------------
mt <- readRDS(file.path(RDS, "matched_tumour_expr_meth.rds")); st <- copy(mt$st); st[, receptor := stat[patient]]
assoc_sub <- function(sel) {
  D <- model.matrix(~ purity_CPE + age, st[sel]); r <- rowcor(resid_rows(rank_rows(mt$X[, sel]), D), resid_rows(rank_rows(mt$E[, sel]), D))
  data.table(symbol = rownames(mt$X), rho = r, p = pval(r, sum(sel) - 4), n = sum(sel))[, padj := p.adjust(p, "BH")]
}
selT <- st$receptor %in% "TNBC" & !is.na(st$purity_CPE) & !is.na(st$age)
selN <- st$receptor %in% "non-TNBC" & !is.na(st$purity_CPE) & !is.na(st$age)
aT <- assoc_sub(selT); aN <- assoc_sub(selN)
log_msg("within-tumour association: TNBC n =", sum(selT), "| non-TNBC n =", sum(selN))

## 4-5. TNBC Tier 1, overlap and heterogeneity -------------------------------------------------------------
map <- unique(fread(file.path(TAB, "methylation_expression_association_matched_tumours.csv"))[, .(symbol, promoter_gene_manifest)])
d <- merge(map, rr[, .(symbol, lfc = log2FoldChange, padj_rna = padj)], by = "symbol")
d <- merge(d, mm, by = "promoter_gene_manifest")
d <- merge(d, aT[, .(symbol, rho_tnbc = rho, padj_assoc = padj, n_tnbc = n)], by = "symbol")
d <- merge(d, aN[, .(symbol, rho_nontnbc = rho, n_nontnbc = n)], by = "symbol")
d[, `:=`(DE = padj_rna < FDR & abs(lfc) >= RNA_LFC, DM = padj_meth < FDR & abs(dbeta) >= METH_DB)]
d[, TNBC_tier1 := DE & DM & sign(lfc) != sign(dbeta) & padj_assoc < FDR & rho_tnbc < 0]
d[is.na(TNBC_tier1), TNBC_tier1 := FALSE]
z <- function(r) atanh(pmin(pmax(r, -0.999), 0.999))
d[, het_p := 2 * pnorm(-abs((z(rho_tnbc) - z(rho_nontnbc)) / sqrt(1 / (n_tnbc - 5) + 1 / (n_nontnbc - 5))))]
overall <- fread(file.path(TAB, "candidates_tier1_frozen.csv"))$symbol
d[, in_overall_tier1 := symbol %in% overall]
d[TNBC_tier1 == TRUE, het_padj := p.adjust(het_p, "BH")]
d[, pattern := fifelse(dbeta > 0 & lfc < 0, "hypermethylated / down", fifelse(dbeta < 0 & lfc > 0, "hypomethylated / up", NA_character_))]
write_tab(d[order(-TNBC_tier1, rho_tnbc)], "tnbc_tcga_all_genes.csv")
tt <- d[TNBC_tier1 == TRUE]
log_msg("TNBC Tier 1:", nrow(tt), "| also overall Tier 1:", sum(tt$in_overall_tier1), "| TNBC-specific:", sum(!tt$in_overall_tier1),
        "| stronger in TNBC (het FDR<0.05, |rho_tnbc|>|rho_non|):", sum(tt$het_padj < FDR & abs(tt$rho_tnbc) > abs(tt$rho_nontnbc), na.rm = TRUE))

## 5b. composition sensitivity within TNBC ------------------------------------------------------------
fr <- fread(file.path(TAB, "deconvolution_EpiDISH_fractions.csv"))[group == "Tumor"]
st[, c("Epi", "Fib") := fr[match(st$patient, patient), .(Epi, Fib)]]
selC <- selT & !is.na(st$Epi)
Dc <- model.matrix(~ Epi + Fib + age, st[selC])
rc <- rowcor(resid_rows(rank_rows(mt$X[, selC]), Dc), resid_rows(rank_rows(mt$E[, selC]), Dc))
ac <- data.table(symbol = rownames(mt$X), rho_comp = rc, p_comp = pval(rc, sum(selC) - 5))[, padj_comp := p.adjust(p_comp, "BH")]
tt <- merge(tt, ac, by = "symbol", all.x = TRUE)
tt[, retained_comp := rho_comp < 0 & padj_comp < FDR]
write_tab(tt[order(rho_tnbc)], "tnbc_tier1_genes.csv")
comp_summ <- tt[, .(genes = .N, retained_after_Epi_Fib_age = sum(retained_comp, na.rm = TRUE)), by = pattern]
log_msg("TNBC Tier 1 retained after composition adjustment:", sum(tt$retained_comp, na.rm = TRUE), "of", nrow(tt)); print(comp_summ)

## 6a. METABRIC replication in ER-/PR-/HER2- tumours --------------------------------------------------------
mb <- file.path(EXT, "cbioportal_brca_metabric")
read_mat <- function(f) { x <- fread(f); x <- x[!is.na(Hugo_Symbol) & Hugo_Symbol != "" & !duplicated(Hugo_Symbol)]
  m <- as.matrix(x[, !intersect(c("Hugo_Symbol", "Entrez_Gene_Id"), names(x)), with = FALSE]); rownames(m) <- x$Hugo_Symbol; m }
M <- read_mat(file.path(mb, "data_methylation_promoters_rrbs.txt")); E <- read_mat(file.path(mb, "data_mrna_illumina_microarray.txt"))
cs <- fread(file.path(mb, "data_clinical_sample.txt"), skip = 4); cp <- fread(file.path(mb, "data_clinical_patient.txt"), skip = 4)
tn <- cs[ER_STATUS == "Negative" & PR_STATUS == "Negative" & HER2_STATUS == "Negative", PATIENT_ID]
smp <- intersect(intersect(colnames(M), colnames(E)), tn)
cl <- cp[match(smp, PATIENT_ID)][, cell := c(Low = 1, Moderate = 2, High = 3)[CELLULARITY]]
okm <- !is.na(cl$cell) & !is.na(cl$AGE_AT_DIAGNOSIS); smp <- smp[okm]; cl <- cl[okm]
D <- model.matrix(~ cell + AGE_AT_DIAGNOSIS, cl)
gm <- intersect(rownames(M), rownames(E))
mres <- rbindlist(lapply(gm, function(g) { x <- M[g, smp]; y <- E[g, smp]; k <- is.finite(x) & is.finite(y)
  if (sum(k) < 40 || sd(x[k]) == 0 || sd(y[k]) == 0) return(NULL)
  ex <- lm.fit(D[k, ], rank(x[k]))$residuals; ey <- lm.fit(D[k, ], rank(y[k]))$residuals; r <- cor(ex, ey)
  data.table(symbol = g, n = sum(k), rho = r, p = pval(r, sum(k) - 4)) }))
mres[, padj := p.adjust(p, "BH")][, inverse := rho < 0 & padj < FDR][, set := fifelse(symbol %in% tt$symbol, "TNBC Tier 1", "Background")]
bg <- mres[set == "Background"]; ts <- mres[set == "TNBC Tier 1"]
metabric_tnbc <- data.table(cohort = "METABRIC ER-/PR-/HER2-", n_tumours = length(smp), tnbc_tier1_tested = nrow(ts),
  pct_inverse_tier1 = round(100 * mean(ts$inverse), 1), pct_inverse_background = round(100 * mean(bg$inverse), 1),
  fisher_p = signif(fisher.test(matrix(c(sum(ts$inverse), sum(!ts$inverse), sum(bg$inverse), sum(!bg$inverse)), 2))$p.value, 3))
write_tab(mres[order(p)], "tnbc_metabric_association.csv"); print(metabric_tnbc)

## 6b. GSE69914 ER-/PR-/HER2- cancers vs normals ---------------------------------------------------------------
mf <- file.path(EXT, "geo", "GSE69914_series_matrix.txt.gz"); allp <- file.path(EXT, "geo", "GSE69914_all_promoter_probes.tsv")
gse <- NULL
if (file.exists(allp)) {
  hdr <- system(sprintf("gzip -dc '%s' | head -100 | grep '^!Sample_characteristics_ch1'", mf), intern = TRUE)
  getf <- function(key) sub(".*: *", "", gsub('"', "", strsplit(hdr[grepl(paste0('"', key), hdr)][1], "\t")[[1]][-1]))
  status <- as.integer(getf("status\\(")); er <- getf("er:"); pr <- getf("pr:"); her2 <- getf("her2:")
  tnbc_c <- status == 2 & er == "0" & pr == "0" & her2 == "0"
  B <- fread(allp); ids <- B[[1]]; B <- as.matrix(B[, -1]); rownames(B) <- ids
  pp <- readRDS(file.path(RDS, "methylation_qc.rds"))$promoter_pairs; invisible(gc())
  pp <- pp[gene %in% tt$promoter_gene_manifest & probe %in% rownames(B)]
  G <- t(vapply(split(pp$probe, pp$gene), function(p) colMeans(B[p, , drop = FALSE], na.rm = TRUE), numeric(ncol(B))))
  cmp <- function(ref, lab) { db <- rowMeans(G[, tnbc_c, drop = FALSE], na.rm = TRUE) - rowMeans(G[, status == ref, drop = FALSE], na.rm = TRUE)
    x <- merge(data.table(promoter_gene_manifest = names(db), dbeta_gse = db), tt[, .(promoter_gene_manifest, dbeta)], by = "promoter_gene_manifest")
    x[, same := sign(dbeta_gse) == sign(dbeta)]
    data.table(cohort = paste("GSE69914 ER-/PR-/HER2- cancers vs", lab), n_tnbc = sum(tnbc_c), n_reference = sum(status == ref),
               tnbc_tier1_tested = nrow(x), pct_same_direction = round(100 * mean(x$same), 1), binomial_p = signif(binom.test(sum(x$same), nrow(x))$p.value, 3)) }
  gse <- rbind(cmp(0, "healthy donors"), cmp(1, "normal-adjacent"))
  print(gse)
}

summ <- data.table(metric = c("TCGA TNBC tumours (RNA) / normals", "TCGA TNBC tumours (450K) / normals", "TNBC with paired normal (RNA)",
  "matched TNBC tumours (association)", "matched non-TNBC tumours (association)", "TNBC DE genes", "TNBC DM promoter genes", "TNBC Tier 1 genes",
  "... hypermethylated / down", "... hypomethylated / up", "... also in overall Tier 1", "... TNBC-specific (not overall Tier 1)",
  "... association stronger in TNBC than non-TNBC (heterogeneity FDR<0.05)",
  "... inverse after Epi + Fib + age adjustment (hyper/down)", "... inverse after Epi + Fib + age adjustment (hypo/up)"),
  value = c(sprintf("%d / %d", sum(sr$group == "Tumor"), sum(sr$group == "Normal")), sprintf("%d / %d", sum(sm$group == "Tumor"), sum(sm$group == "Normal")),
    n_pairs_tnbc, sum(selT), sum(selN), sum(d$DE, na.rm = TRUE), sum(d$DM, na.rm = TRUE), nrow(tt),
    sum(tt$pattern %in% "hypermethylated / down"), sum(tt$pattern %in% "hypomethylated / up"), sum(tt$in_overall_tier1), sum(!tt$in_overall_tier1),
    sum(tt$het_padj < FDR & abs(tt$rho_tnbc) > abs(tt$rho_nontnbc), na.rm = TRUE),
    sprintf("%d/%d", sum(tt[pattern %in% "hypermethylated / down"]$retained_comp, na.rm = TRUE), sum(tt$pattern %in% "hypermethylated / down")),
    sprintf("%d/%d", sum(tt[pattern %in% "hypomethylated / up"]$retained_comp, na.rm = TRUE), sum(tt$pattern %in% "hypomethylated / up"))))
write_tab(summ, "tnbc_summary.csv"); print(summ)
write_tab(rbind(metabric_tnbc, gse, fill = TRUE), "tnbc_replication_summary.csv")
