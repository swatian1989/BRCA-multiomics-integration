###############################################################################
# 14_cell_line_model.R - CELL-MODEL evidence (kept separate from patients)
# CCLE breast cancer cell lines (Ghandi et al. 2019): RRBS promoter methylation
# (TSS +/-1 kb, averaged over a gene's TSSs) vs RNA-seq log2(RPKM+1) across
# breast lines. Tests whether candidates show inverse methylation-expression
# coupling in cancer cells without stromal/immune admixture.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages(library(data.table))
cc <- file.path(EXT, "ccle_legacy")
r <- fread(file.path(cc, "CCLE_RRBS_TSS1kb_20181022.txt.gz"))
idcol <- names(r)[1]
meta_cols <- intersect(names(r), c(idcol, "gene", "CpG_sites_hg19", "avg_coverage", "TSS_id", "Gene"))
lines_r <- grep("_BREAST$", names(r), value = TRUE)
gene <- if ("gene" %in% names(r)) r$gene else sub("_.*$", "", r[[idcol]])
R <- as.matrix(r[, ..lines_r]); suppressWarnings(storage.mode(R) <- "double")
R <- rowsum(R, gene, na.rm = TRUE) / rowsum((!is.na(R)) * 1, gene)
e <- fread(file.path(cc, "CCLE_RNAseq_genes_rpkm_20180929.gct.gz"), skip = 2)
lines_e <- grep("_BREAST$", names(e), value = TRUE)
X <- as.matrix(e[, ..lines_e]); X <- log2(X + 1)
o <- order(e$Description, -rowMeans(X)); X <- X[o, ]; d <- e$Description[o]
X <- X[!duplicated(d), ]; rownames(X) <- d[!duplicated(d)]
ln <- intersect(lines_r, lines_e); gs <- intersect(rownames(R), rownames(X))
log_msg("CCLE breast lines with RRBS + RNA:", length(ln), "| genes:", length(gs))
res <- rbindlist(lapply(gs, function(g) {
  x <- R[g, ln]; y <- X[g, ln]; k <- is.finite(x) & is.finite(y)
  if (sum(k) < 15 || sd(x[k]) < 0.02 || sd(y[k]) == 0) return(NULL)
  ct <- suppressWarnings(cor.test(x[k], y[k], method = "spearman", exact = FALSE))
  data.table(symbol = g, n_lines = sum(k), rho = unname(ct$estimate), p = ct$p.value)
}))
res[, padj := p.adjust(p, "BH")]
cand <- fread(file.path(TAB, "candidates_patient_matched_all_genes.csv"))[, .(symbol, tier)]
res <- merge(res, cand, by = "symbol", all.x = TRUE)
res[, set := fifelse(tier %in% "Tier 1: convergent", "Tier 1", fifelse(tier %in% "Tier 2: RNA + promoter methylation", "Tier 2", "Background (all other genes)"))]
res[, inverse_FDR05 := rho < 0 & padj < FDR]
write_tab(res[order(p)], "model_CCLE_breast_methylation_expression.csv")
bg <- res[set == "Background (all other genes)"]
summ <- res[, .(genes = .N, median_rho = round(median(rho), 3), pct_inverse_FDR05 = round(100 * mean(inverse_FDR05), 1)), by = set]
summ[, fisher_p_vs_background := sapply(set, function(s) if (s == "Background (all other genes)") NA_real_ else {
  z <- res[set == s]; fisher.test(matrix(c(sum(z$inverse_FDR05), sum(!z$inverse_FDR05), sum(bg$inverse_FDR05), sum(!bg$inverse_FDR05)), 2))$p.value })]
summ[, n_cell_lines := length(ln)]
write_tab(summ, "model_CCLE_summary.csv"); print(summ)
