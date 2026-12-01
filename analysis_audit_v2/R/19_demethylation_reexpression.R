###############################################################################
# 19_demethylation_reexpression.R  - CELL-MODEL perturbation evidence
# Question: are Tier 1 hypermethylated/down-regulated genes re-expressed when
# DNA methylation is removed pharmacologically (5-aza-2'-deoxycytidine)?
# Data (independent of TCGA; Affymetrix U133 Plus 2.0, log2 RMA):
#   GSE22250 (Dedeurwaerder et al. 2011): 7 breast cancer lines, untreated vs
#            5-aza-dC (1 uM); MCF10A and lymphoid samples excluded
#   GSE71363 : MCF7 and MDA-MB-231, DMSO vs 5-aza-dC (4 days), duplicates;
#            non-tumorigenic MCF12A excluded
# Gene sets compared (fixed by script 07, before this analysis):
#   Tier 1 hyper/down (test), Tier 2 hyper/down, Tier 1 hypo/up (negative
#   control), "RNA-only" down-regulated genes without promoter change
#   (control for "down in tumours"), all other genes (background).
# Mechanistic check: in GSE22250, induction of Tier 1 hyper/down genes is
# related to each line's own promoter methylation measured by CCLE RRBS.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(limma); library(GEOquery) })
geo <- file.path(EXT, "geo")

read_annot <- function(f) {
  l <- readLines(gzfile(f)); b <- grep("^!platform_table_begin", l); e <- grep("^!platform_table_end", l)
  a <- fread(text = l[(b + 1):(e - 1)], sep = "\t", quote = "", select = c("ID", "Gene symbol"))
  setnames(a, c("probe", "symbol")); a[symbol != "" & !grepl("///", symbol)]
}
collapse <- function(X, annot) {
  a <- annot[probe %in% rownames(X)]; X <- X[a$probe, , drop = FALSE]
  o <- order(a$symbol, -rowMeans(X, na.rm = TRUE)); X <- X[o, ]; s <- a$symbol[o]
  X <- X[!duplicated(s), ]; rownames(X) <- s[!duplicated(s)]; X
}
ann <- read_annot(file.path(geo, "GPL570.annot.gz"))

cand <- fread(file.path(TAB, "candidates_patient_matched_all_genes.csv"))
gset <- function(sym) {
  t <- cand$tier[match(sym, cand$symbol)]; p <- cand$pattern[match(sym, cand$symbol)]; l <- cand$lfc_paired[match(sym, cand$symbol)]
  fifelse(t %in% "Tier 1: convergent" & p %in% "hypermethylated / down", "Tier 1 hyper/down",
  fifelse(t %in% "Tier 1: convergent" & p %in% "hypomethylated / up", "Tier 1 hypo/up",
  fifelse(t %in% "Tier 2: RNA + promoter methylation" & p %in% "hypermethylated / down", "Tier 2 hyper/down",
  fifelse(t %in% "RNA only" & !is.na(l) & l < 0, "RNA-only down (no promoter change)", "Background"))))
}

## GSE22250 ---------------------------------------------------------------------------
e1 <- getGEO(filename = file.path(geo, "GSE22250_series_matrix.txt.gz"), getGPL = FALSE, returnType = "ExpressionSet")
p1 <- pData(e1); tl <- p1$title
keep1 <- grepl("^Breast cancer cell line", tl)
line1 <- sub("^Breast cancer cell line (.*) (WT|5[ -]AZA) \\(expression data\\)$", "\\1", tl[keep1])
trt1 <- ifelse(grepl("AZA", tl[keep1]), "AZA", "Control")
X1 <- collapse(exprs(e1)[, keep1], ann)
stopifnot(all(table(line1, trt1) == 1))
f1 <- eBayes(lmFit(X1, model.matrix(~ factor(line1) + factor(trt1, levels = c("Control", "AZA")))))
r1 <- topTable(f1, coef = ncol(f1$design), number = Inf, sort.by = "none")
g1 <- data.table(symbol = rownames(r1), logFC = r1$logFC, pvalue = r1$P.Value, padj = r1$adj.P.Val, set = gset(rownames(r1)))
per_line <- rbindlist(lapply(unique(line1), function(L) data.table(symbol = rownames(X1), line = L,
  logFC = X1[, line1 == L & trt1 == "AZA"] - X1[, line1 == L & trt1 == "Control"], base_expr = X1[, line1 == L & trt1 == "Control"])))
log_msg("GSE22250:", length(unique(line1)), "breast cancer lines:", paste(unique(line1), collapse = ", "))

## GSE71363 ---------------------------------------------------------------------------
e2 <- getGEO(filename = file.path(geo, "GSE71363_series_matrix.txt.gz"), getGPL = FALSE, returnType = "ExpressionSet")
p2 <- pData(e2); t2 <- p2$title
keep2 <- grepl("^(MCF7|MDA-MB-231) ", t2) & grepl("DMSO|5-AZA", t2)
line2 <- sub(" .*", "", t2[keep2]); trt2 <- ifelse(grepl("5-AZA", t2[keep2]), "AZA", "Control")
X2 <- collapse(exprs(e2)[, keep2], ann)
f2 <- eBayes(lmFit(X2, model.matrix(~ factor(line2) + factor(trt2, levels = c("Control", "AZA")))))
r2 <- topTable(f2, coef = ncol(f2$design), number = Inf, sort.by = "none")
g2 <- data.table(symbol = rownames(r2), logFC = r2$logFC, pvalue = r2$P.Value, padj = r2$adj.P.Val, set = gset(rownames(r2)))
log_msg("GSE71363:", sum(keep2), "arrays;", paste(unique(line2), collapse = ", "), "DMSO vs 5-aza-dC")

summ_set <- function(g, label) {
  bg <- g[set == "Background", logFC]; rc <- g[set == "RNA-only down (no promoter change)", logFC]
  g[, .(dataset = label, genes = .N, median_logFC = round(median(logFC), 3), pct_up = round(100 * mean(logFC > 0), 1),
        pct_induced_FDR05 = round(100 * mean(logFC > 0 & padj < FDR), 1),
        wilcox_p_vs_background = if (set[1] == "Background") NA_real_ else signif(wilcox.test(logFC, bg)$p.value, 3),
        wilcox_p_vs_RNAonly_down = if (set[1] %in% c("Background", "RNA-only down (no promoter change)")) NA_real_ else signif(wilcox.test(logFC, rc)$p.value, 3)),
    by = set][order(match(set, c("Tier 1 hyper/down", "Tier 2 hyper/down", "Tier 1 hypo/up", "RNA-only down (no promoter change)", "Background")))]
}
summ <- rbind(summ_set(g1, "GSE22250 (7 lines, 5-aza-dC vs untreated)"), summ_set(g2, "GSE71363 (MCF7, MDA-MB-231; 5-aza-dC vs DMSO)"))
write_tab(g1[order(pvalue)], "demethylation_GSE22250_genes.csv"); write_tab(g2[order(pvalue)], "demethylation_GSE71363_genes.csv")
write_tab(summ, "demethylation_summary.csv"); print(summ)

## Mechanistic check with CCLE promoter methylation of the same lines -----------------------
cc <- file.path(EXT, "ccle_legacy")
r <- fread(file.path(cc, "CCLE_RRBS_TSS1kb_20181022.txt.gz"))
map <- c(`MCF-7` = "MCF7_BREAST", T47D = "T47D_BREAST", SKBR3 = "SKBR3_BREAST", BT20 = "BT20_BREAST",
         `MDA-MB-231` = "MDAMB231_BREAST", `MDA-MB-361` = "MDAMB361_BREAST", `ZR-75-1` = "ZR751_BREAST")
cols <- intersect(map, names(r))
gene <- sub("_.*$", "", r[[1]])
R <- as.matrix(r[, ..cols]); suppressWarnings(storage.mode(R) <- "double")
R <- rowsum(R, gene, na.rm = TRUE) / rowsum((!is.na(R)) * 1, gene)
pl <- per_line[symbol %in% cand[tier == "Tier 1: convergent" & pattern == "hypermethylated / down", symbol]]
pl[, ccle_beta := mapply(function(s, L) if (s %in% rownames(R) && map[L] %in% colnames(R)) R[s, map[L]] else NA_real_, symbol, line)]
pl[, meth_class := fifelse(ccle_beta >= 0.5, "methylated (beta>=0.5)", fifelse(ccle_beta < 0.2, "unmethylated (beta<0.2)", "intermediate"))]
write_tab(pl, "demethylation_tier1_per_line_vs_CCLE_methylation.csv")
mm <- pl[!is.na(ccle_beta)]
mech <- mm[, .(gene_line_pairs = .N, median_logFC = round(median(logFC), 3), pct_logFC_gt_0.5 = round(100 * mean(logFC > 0.5), 1)), by = meth_class]
mech[, wilcox_p_methylated_vs_unmethylated := signif(wilcox.test(mm[meth_class == "methylated (beta>=0.5)", logFC], mm[meth_class == "unmethylated (beta<0.2)", logFC])$p.value, 3)]
mech[, spearman_rho_beta_vs_logFC := round(cor(mm$ccle_beta, mm$logFC, method = "spearman"), 3)]
mech[, spearman_p := signif(cor.test(mm$ccle_beta, mm$logFC, method = "spearman", exact = FALSE)$p.value, 3)]
write_tab(mech, "demethylation_mechanistic_summary.csv"); print(mech)
