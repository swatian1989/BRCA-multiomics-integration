###############################################################################
# 20_celltype_deconvolution.R - sensitivity to cell-type composition (TCGA)
# EpiDISH robust partial correlations (RPC) with the centEpiFibIC.m reference
# estimate epithelial, fibroblast and immune-cell fractions from 450K betas.
# Tier 1 robustness is re-tested with these fractions as covariates:
#   (a) within-tumour association: partial Spearman adjusted for epithelial +
#       fibroblast fractions + PAM50 + age (replacing CPE purity), and with CPE
#       added as well
#   (b) paired tumour-normal promoter methylation: ~ patient + group + Epi + Fib
#   (c) paired tumour-normal RNA (limma-voom): ~ patient + group + Epi + Fib, in
#       patients whose tumour and normal both have 450K-derived fractions;
#       the same model without fractions is fitted on the same patients to
#       separate subset effects from adjustment effects
# Note: in tumour-normal models, adjustment for epithelial content partly
# removes genuine tumour biology, so retention under (b)-(c) is conservative.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(EpiDISH); library(limma); library(edgeR) })

me <- readRDS(file.path(RDS, "methylation_qc.rds"))
data(centEpiFibIC.m, package = "EpiDISH")
ref <- centEpiFibIC.m[intersect(rownames(centEpiFibIC.m), rownames(me$betas)), ]
log_msg("EpiDISH reference CpGs available:", nrow(ref), "of", nrow(centEpiFibIC.m))
est <- epidish(beta.m = me$betas[rownames(ref), ], ref.m = ref, method = "RPC")$estF
fr <- data.table(barcode = rownames(est), Epi = est[, "Epi"], Fib = est[, "Fib"], IC = est[, "IC"])
fr <- merge(me$samples[, .(barcode, patient, group, purity_CPE, pam50, age)], fr, by = "barcode")
prom <- me$promoter; ms <- me$samples; rm(me); invisible(gc())
write_tab(fr, "deconvolution_EpiDISH_fractions.csv")
fs <- fr[, .(n = .N, median_Epi = round(median(Epi), 3), median_Fib = round(median(Fib), 3), median_IC = round(median(IC), 3)), by = group]
rT <- fr[group == "Tumor" & !is.na(purity_CPE)]
fs[, spearman_Epi_vs_CPE_tumours := round(cor(rT$Epi, rT$purity_CPE, method = "spearman"), 3)]
print(fs)

t1 <- fread(file.path(TAB, "candidates_tier1_frozen.csv"))
rank_rows <- function(M) t(apply(M, 1, rank, ties.method = "average"))
resid_rows <- function(R, D) { Q <- qr(D); R - t(qr.fitted(Q, t(R))) }
rowcor <- function(A, B) rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2))
pval <- function(r, df) 2 * pt(-abs(r * sqrt(df / pmax(1 - r^2, 1e-12))), df)

## (a) within-tumour association with composition covariates ---------------------------
mt <- readRDS(file.path(RDS, "matched_tumour_expr_meth.rds"))
st <- copy(mt$st); st[, c("Epi", "Fib") := fr[group == "Tumor"][match(st$patient, patient), .(Epi, Fib)]]
ok <- !is.na(st$Epi) & !is.na(st$age) & st$pam50 %in% c("LumA", "LumB", "Her2", "Basal", "Normal")
Rx <- rank_rows(mt$X[, ok]); Ry <- rank_rows(mt$E[, ok])
assoc_fit <- function(D, label) {
  r <- rowcor(resid_rows(Rx, D), resid_rows(Ry, D)); p <- pval(r, sum(ok) - 2 - (ncol(D) - 1))
  data.table(symbol = rownames(mt$X), model = label, n = sum(ok), rho = r, p = p)[, padj := p.adjust(p, "BH")]
}
okc <- ok & !is.na(st$purity_CPE)
A1 <- assoc_fit(model.matrix(~ Epi + Fib + factor(pam50) + age, st[ok]), "Epi + Fib + PAM50 + age")
Rx <- rank_rows(mt$X[, okc]); Ry <- rank_rows(mt$E[, okc]); ok <- okc
A2 <- assoc_fit(model.matrix(~ Epi + Fib + purity_CPE + factor(pam50) + age, st[okc]), "Epi + Fib + CPE + PAM50 + age")
A <- rbind(A1, A2); write_tab(A, "deconvolution_association_all_genes.csv")

## (b) paired tumour-normal promoter methylation + composition -----------------------------
co <- readRDS(file.path(RDS, "cohorts.rds"))
toM <- function(b) { b <- pmin(pmax(b, 1e-3), 1 - 1e-3); log2(b / (1 - b)) }
sp <- copy(ms)[, col := .I][patient %in% co$pairs_me]
sp <- merge(sp, fr[, .(barcode, Epi, Fib)], by = "barcode")
dB <- model.matrix(~ factor(patient) + Epi + Fib + factor(group, levels = c("Normal", "Tumor")), sp)
fB <- eBayes(lmFit(toM(prom[, sp$col]), dB), robust = TRUE)
mB <- topTable(fB, coef = ncol(dB), number = Inf, sort.by = "none")
mB <- data.table(gene = rownames(mB), logFC_M_adj = mB$logFC, padj_adj = mB$adj.P.Val)

## (c) paired tumour-normal RNA (voom) with and without composition -------------------------
rna <- readRDS(file.path(RDS, "rna_all_counts.rds"))
rs <- co$rna
both <- intersect(intersect(co$pairs_rna, co$pairs_me), fr$patient)
sr <- rs[patient %in% both]
sr[, c("Epi", "Fib") := fr[match(paste(sr$patient, sr$group), paste(fr$patient, fr$group)), .(Epi, Fib)]]
sr <- sr[!is.na(Epi)]; sr <- sr[patient %in% sr[, .N, by = patient][N == 2, patient]]
cnt <- rna$counts[, sr$barcode]; keep <- rowSums(cnt >= 10) >= length(unique(sr$patient)); cnt <- cnt[keep, ]
dge <- calcNormFactors(DGEList(cnt))
voom_fit <- function(D) { v <- voom(dge, D); tt <- topTable(eBayes(lmFit(v, D)), coef = ncol(D), number = Inf, sort.by = "none")
  data.table(gene_id = rownames(tt), logFC = tt$logFC, padj = tt$adj.P.Val) }
grp <- factor(sr$group, levels = c("Normal", "Tumor"))
V0 <- voom_fit(model.matrix(~ factor(sr$patient) + grp))
V1 <- voom_fit(model.matrix(~ factor(sr$patient) + sr$Epi + sr$Fib + grp))
gmap <- rna$genes[, .(gene_id, symbol = gene_name)]
V <- merge(merge(V0, V1, by = "gene_id", suffixes = c("_unadj", "_adj")), gmap, by = "gene_id")
setorder(V, symbol, padj_adj); V <- V[!duplicated(symbol)]
log_msg("RNA composition model:", length(unique(sr$patient)), "patients with tumour + normal RNA and 450K fractions")

## Tier 1 retention ------------------------------------------------------------------------
t1s <- t1[, .(symbol, promoter_gene_manifest, lfc_paired, dbeta_paired)]
ra <- merge(t1s, A1[, .(symbol, rho_a1 = rho, padj_a1 = padj)], by = "symbol", all.x = TRUE)
ra <- merge(ra, A2[, .(symbol, rho_a2 = rho, padj_a2 = padj)], by = "symbol", all.x = TRUE)
ra <- merge(ra, mB, by.x = "promoter_gene_manifest", by.y = "gene", all.x = TRUE)
ra <- merge(ra, V[, .(symbol, logFC_rna_unadj = logFC_unadj, padj_rna_unadj = padj_unadj, logFC_rna_adj = logFC_adj, padj_rna_adj = padj_adj)], by = "symbol", all.x = TRUE)
write_tab(ra, "deconvolution_tier1_robustness.csv")
ret <- function(x) sprintf("%d/%d (%.1f%%)", sum(x, na.rm = TRUE), sum(!is.na(x)), 100 * mean(x, na.rm = TRUE))
summ <- data.table(
  analysis = c("Within-tumour association: Epi + Fib + PAM50 + age", "Within-tumour association: Epi + Fib + CPE + PAM50 + age",
               "Paired promoter methylation: + Epi + Fib", "Paired RNA (voom), same patients, unadjusted", "Paired RNA (voom): + Epi + Fib"),
  n = c(A1$n[1], A2$n[1], length(unique(sp$patient)), length(unique(sr$patient)), length(unique(sr$patient))),
  tier1_retained = c(ret(ra$rho_a1 < 0 & ra$padj_a1 < FDR), ret(ra$rho_a2 < 0 & ra$padj_a2 < FDR),
                     ret(sign(ra$logFC_M_adj) == sign(ra$dbeta_paired) & ra$padj_adj < FDR),
                     ret(sign(ra$logFC_rna_unadj) == sign(ra$lfc_paired) & ra$padj_rna_unadj < FDR),
                     ret(sign(ra$logFC_rna_adj) == sign(ra$lfc_paired) & ra$padj_rna_adj < FDR)),
  criterion = c("rho<0, FDR<0.05", "rho<0, FDR<0.05", "same direction, FDR<0.05", "same direction, FDR<0.05", "same direction, FDR<0.05"))
write_tab(summ, "deconvolution_summary.csv"); write_tab(fs, "deconvolution_fraction_summary.csv"); print(summ)
