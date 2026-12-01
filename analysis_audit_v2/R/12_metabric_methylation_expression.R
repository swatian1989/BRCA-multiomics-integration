###############################################################################
# 12_metabric_methylation_expression.R - INDEPENDENT cohort (METABRIC)
# Promoter methylation (RRBS; promoter = -500/+50 bp of TSS, Batra et al. 2021)
# and Illumina expression measured in the SAME METABRIC tumours.
# Tests whether the frozen TCGA candidates show an inverse within-tumour
# association in an independent cohort, adjusted for PAM50/claudin subtype,
# tumour cellularity and age; compares against all genes (background).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages(library(data.table))
mb <- file.path(EXT, "cbioportal_brca_metabric")
read_mat <- function(f) {
  x <- fread(f); x <- x[!is.na(Hugo_Symbol) & Hugo_Symbol != "" & !duplicated(Hugo_Symbol)]
  drop <- intersect(c("Hugo_Symbol", "Entrez_Gene_Id"), names(x))
  m <- as.matrix(x[, !drop, with = FALSE]); rownames(m) <- x$Hugo_Symbol; m
}
M <- read_mat(file.path(mb, "data_methylation_promoters_rrbs.txt"))
E <- read_mat(file.path(mb, "data_mrna_illumina_microarray.txt"))
cp <- fread(file.path(mb, "data_clinical_patient.txt"), skip = 4)
sm <- intersect(colnames(M), colnames(E))
cl <- cp[match(sm, PATIENT_ID)]
cl[, cell := c(Low = 1, Moderate = 2, High = 3)[CELLULARITY]]
ok <- !is.na(cl$cell) & !is.na(cl$AGE_AT_DIAGNOSIS) & cl$CLAUDIN_SUBTYPE %in% c("LumA", "LumB", "Her2", "Basal", "Normal", "claudin-low")
sm <- sm[ok]; cl <- cl[ok]
genes <- intersect(rownames(M), rownames(E))
log_msg("METABRIC tumours with RRBS + expression + covariates:", length(sm), "| genes in both:", length(genes))
D <- model.matrix(~ cell + factor(CLAUDIN_SUBTYPE) + AGE_AT_DIAGNOSIS, cl)

res <- rbindlist(lapply(genes, function(g) {
  x <- M[g, sm]; y <- E[g, sm]; k <- is.finite(x) & is.finite(y)
  if (sum(k) < 100 || sd(x[k]) == 0 || sd(y[k]) == 0) return(NULL)
  rx <- rank(x[k]); ry <- rank(y[k]); Dk <- D[k, , drop = FALSE]
  r0 <- cor(rx, ry)
  ex <- lm.fit(Dk, rx)$residuals; ey <- lm.fit(Dk, ry)$residuals
  r1 <- cor(ex, ey); df <- sum(k) - 2 - (ncol(Dk) - 1)
  data.table(symbol = g, n = sum(k), rho_raw = r0, rho_adj = r1,
             p_adj = 2 * pt(-abs(r1 * sqrt(df / (1 - r1^2))), df))
}))
res[, padj_adj := p.adjust(p_adj, "BH")]

cand <- fread(file.path(TAB, "candidates_patient_matched_all_genes.csv"))[, .(symbol, tier, pattern)]
res <- merge(res, cand, by = "symbol", all.x = TRUE)
res[, set := fifelse(tier == "Tier 1: convergent", "Tier 1", fifelse(tier == "Tier 2: RNA + promoter methylation", "Tier 2", "Background (all other genes)"))]
res[is.na(set), set := "Background (all other genes)"]
res[set != "Background (all other genes)", padj_within_set := p.adjust(p_adj, "BH"), by = set]
res[, replicated_inverse := rho_adj < 0 & padj_adj < FDR]
write_tab(res[order(p_adj)], "validation_METABRIC_methylation_expression.csv")

summ <- res[, .(genes = .N, median_rho_adj = round(median(rho_adj), 3),
                pct_inverse_FDR05 = round(100 * mean(replicated_inverse), 1)), by = set]
bg <- res[set == "Background (all other genes)"]
summ[, fisher_p_vs_background := sapply(set, function(s) {
  if (s == "Background (all other genes)") return(NA_real_)
  z <- res[set == s]; fisher.test(matrix(c(sum(z$replicated_inverse), sum(!z$replicated_inverse),
                                            sum(bg$replicated_inverse), sum(!bg$replicated_inverse)), 2))$p.value })]
summ[, `:=`(n_tumours = length(sm), covariates = "PAM50/claudin subtype, cellularity, age")]
write_tab(summ, "validation_METABRIC_summary.csv"); print(summ)
