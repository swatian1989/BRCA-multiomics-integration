###############################################################################
# 06_methylation_expression_association.R
# Patient-matched primary tumours only (same patient, RNA + 450K).
# Gene-level promoter beta vs log2 normalised expression:
#   raw Spearman rho (as in the original script)
#   partial Spearman adjusted for tumour purity (CPE), PAM50 and age  [PRIMARY]
#   + gene-level log2 copy number (TCGA PanCancer Atlas, same patients)
#   subtype-specific partial rho and a heterogeneity test (exploratory)
# Partial Spearman = Pearson correlation of rank residuals after regressing
# both ranks on the covariates; df = n - 2 - k.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(DESeq2); library(AnnotationDbi); library(org.Hs.eg.db) })

rna <- readRDS(file.path(RDS, "rna_all_counts.rds"))
co  <- readRDS(file.path(RDS, "cohorts.rds"))
me  <- readRDS(file.path(RDS, "methylation_qc.rds"))
prom <- me$promoter; ms <- me$samples; rm(me); invisible(gc())

st <- co$rna[group == "Tumor" & patient %in% co$matched_tumours][order(patient)]
mcol <- match(st$patient, ms$patient[ms$group == "Tumor"])
P <- prom[, ms$group == "Tumor"][, mcol]
colnames(P) <- st$patient
cnt <- rna$counts[, st$barcode]; colnames(cnt) <- st$patient
keep <- rowSums(cnt >= 10) >= ceiling(0.1 * ncol(cnt))
cnt <- cnt[keep, ]
sf <- estimateSizeFactorsForMatrix(cnt)
E <- log2(sweep(cnt, 2, sf, "/") + 1)
g <- rna$genes[match(rownames(E), rna$genes$gene_id)]
## one Ensembl gene per symbol: highest mean expression
ord <- order(g$gene_name, -rowMeans(E))
E <- E[ord, ]; g <- g[ord]
first <- !duplicated(g$gene_name)
E <- E[first, ]; rownames(E) <- g$gene_name[first]

## symbol harmonisation: UCSC refGene (hg19 manifest) -> GENCODE v36 names
pg <- rownames(P)
direct <- pg %in% rownames(E)
alias <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = pg[!direct], keytype = "ALIAS", columns = "SYMBOL"))
alias <- as.data.table(alias)[!is.na(SYMBOL) & SYMBOL %in% rownames(E) & !(SYMBOL %in% pg)]
alias <- alias[, if (uniqueN(SYMBOL) == 1) .SD[1], by = ALIAS]
alias <- alias[!duplicated(SYMBOL)]
map <- rbind(data.table(promoter_gene = pg[direct], symbol = pg[direct]),
             data.table(promoter_gene = alias$ALIAS, symbol = alias$SYMBOL))
log_msg("promoter genes:", length(pg), "| matched to expressed genes:", nrow(map), "(direct", sum(direct), ", alias", nrow(alias), ")")
X <- P[map$promoter_gene, , drop = FALSE]; Y <- E[map$symbol, , drop = FALSE]
rownames(X) <- rownames(Y) <- map$symbol

rank_rows <- function(M) t(apply(M, 1, rank, ties.method = "average"))
resid_rows <- function(R, D) { Q <- qr(D); R - t(qr.fitted(Q, t(R))) }
rowcor <- function(A, B) rowSums(A * B) / sqrt(rowSums(A^2) * rowSums(B^2))
pval <- function(r, df) 2 * pt(-abs(r * sqrt(df / pmax(1 - r^2, 1e-12))), df)

Rx <- rank_rows(X); Ry <- rank_rows(Y)
n <- ncol(X)
res <- data.table(symbol = map$symbol, promoter_gene_manifest = map$promoter_gene)
## raw Spearman
one <- matrix(1, n, 1)
r0 <- rowcor(resid_rows(Rx, one), resid_rows(Ry, one))
res[, `:=`(n_raw = n, rho_raw = r0, p_raw = pval(r0, n - 2))]

## adjusted: purity + PAM50 + age
ok <- st$patient %in% co$matched_tumours_cov
D <- model.matrix(~ purity_CPE + factor(pam50) + age, st[ok])
ex <- resid_rows(Rx[, ok], D); ey <- resid_rows(Ry[, ok], D)
r1 <- rowcor(ex, ey); k1 <- ncol(D) - 1
res[, `:=`(n_adj = sum(ok), rho_adj = r1, p_adj = pval(r1, sum(ok) - 2 - k1))]

## + copy number (same TCGA patients, PanCancer Atlas log2 CNA)
cna_f <- file.path(EXT, "cbioportal_tcga_brca_pancan_atlas_2018", "data_log2_cna.txt")
if (file.exists(cna_f)) {
  cn <- fread(cna_f)
  cn <- cn[!is.na(Hugo_Symbol) & !duplicated(Hugo_Symbol)]
  cm <- as.matrix(cn[, -(1:2)]); rownames(cm) <- cn$Hugo_Symbol
  colnames(cm) <- substr(colnames(cm), 1, 12)
  okc <- ok & st$patient %in% colnames(cm)
  gc_ <- intersect(rownames(X), rownames(cm))
  Zc <- cm[gc_, st$patient[okc], drop = FALSE]
  good <- rowSums(is.na(Zc)) == 0 & apply(Zc, 1, sd) > 0
  gc_ <- gc_[good]
  D2 <- model.matrix(~ purity_CPE + factor(pam50) + age, st[okc])
  ex2 <- resid_rows(Rx[gc_, okc], D2); ey2 <- resid_rows(Ry[gc_, okc], D2)
  ez2 <- resid_rows(rank_rows(Zc[gc_, , drop = FALSE]), D2)
  rxy <- rowcor(ex2, ey2); rxz <- rowcor(ex2, ez2); ryz <- rowcor(ey2, ez2)
  r2 <- (rxy - rxz * ryz) / sqrt((1 - rxz^2) * (1 - ryz^2))
  k2 <- ncol(D2)  # covariates (minus intercept) + CNA
  cnres <- data.table(symbol = gc_, n_cna = sum(okc), rho_cna_expr = ryz, rho_adj_cna = r2, p_adj_cna = pval(r2, sum(okc) - 2 - k2))
  res <- merge(res, cnres, by = "symbol", all.x = TRUE)
  log_msg("CNA-adjusted model:", length(gc_), "genes;", sum(okc), "tumours")
} else log_msg("CNA file not found; run 06a_download_external.R for the CNA-adjusted model")

## subtype-specific partial rho (purity + age) and heterogeneity --------------------
subs <- c("LumA", "LumB", "Basal", "Her2")
zs <- ws <- list()
for (s_ in subs) {
  oks <- ok & st$pam50 == s_
  Ds <- model.matrix(~ purity_CPE + age, st[oks])
  rs <- rowcor(resid_rows(rank_rows(X[, oks]), Ds), resid_rows(rank_rows(Y[, oks]), Ds))
  rs <- rs[match(res$symbol, rownames(X))]
  res[, (paste0("rho_", s_)) := rs][, (paste0("n_", s_)) := sum(oks)]
  zs[[s_]] <- atanh(pmin(pmax(rs, -0.999), 0.999)); ws[[s_]] <- sum(oks) - 3 - 2
}
Z <- do.call(cbind, zs); W <- unlist(ws)
zbar <- as.vector(Z %*% W) / sum(W)
Qs <- rowSums(sweep((Z - zbar)^2, 2, W, "*"))
res[, `:=`(subtype_Q = Qs, subtype_Q_p = pchisq(Qs, df = length(subs) - 1, lower.tail = FALSE))]

res[, `:=`(padj_raw = p.adjust(p_raw, "BH"), padj_adj = p.adjust(p_adj, "BH"),
           subtype_Q_padj = p.adjust(subtype_Q_p, "BH"))]
if ("p_adj_cna" %in% names(res)) res[, padj_adj_cna := p.adjust(p_adj_cna, "BH")]
setorder(res, p_adj)
write_tab(res, "methylation_expression_association_matched_tumours.csv")

summ <- data.table(metric = c("matched tumours (raw)", "matched tumours with purity+PAM50+age", "genes tested",
  "raw: FDR<0.05 & rho<0", "adjusted: FDR<0.05 & rho<0", "adjusted: FDR<0.05 & rho<=-0.3",
  "raw inverse genes losing FDR<0.05 after adjustment", "adjusted: FDR<0.05 & rho>0",
  "subtype heterogeneity FDR<0.05"),
  value = c(n, sum(ok), nrow(res), sum(res$padj_raw < FDR & res$rho_raw < 0), sum(res$padj_adj < FDR & res$rho_adj < 0),
    sum(res$padj_adj < FDR & res$rho_adj <= -0.3),
    sum(res$padj_raw < FDR & res$rho_raw < 0 & !(res$padj_adj < FDR & res$rho_adj < 0)),
    sum(res$padj_adj < FDR & res$rho_adj > 0), sum(res$subtype_Q_padj < FDR)))
if ("padj_adj_cna" %in% names(res)) summ <- rbind(summ, data.table(
  metric = c("CNA model: genes", "CNA model: FDR<0.05 & rho<0"),
  value = c(sum(!is.na(res$p_adj_cna)), sum(res$padj_adj_cna < FDR & res$rho_adj_cna < 0, na.rm = TRUE))))
write_tab(summ, "methylation_expression_summary.csv"); print(summ)
saveRDS(list(E = Y, X = X, st = st), file.path(RDS, "matched_tumour_expr_meth.rds"))
