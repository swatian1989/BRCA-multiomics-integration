###############################################################################
# 11_results_numbers.R - collects every number quoted in the manuscript into
# one table (tables/results_numbers.csv) so text and outputs can be reconciled.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages(library(data.table))
grab <- function(f, section) {
  p <- file.path(TAB, f); if (!file.exists(p)) return(NULL)
  x <- fread(p, colClasses = "character")
  if (all(c("metric", "value") %in% names(x))) return(x[, .(section, metric, value)])
  if (all(c("step", "n") %in% names(x))) return(x[, .(section, metric = step, value = n)])
  NULL
}
out <- rbindlist(list(
  grab("sample_flow.csv", "Sample flow"), grab("methylation_probe_flow.csv", "Probe QC"),
  grab("rna_model_concordance.csv", "RNA models"), grab("methylation_summary.csv", "Methylation"),
  grab("methylation_expression_summary.csv", "Methylation-expression"), grab("rppa_summary.csv", "RPPA")))
tc <- fread(file.path(TAB, "candidate_tier_counts.csv"))
out <- rbind(out, tc[, .(section = "Candidate tiers", metric = paste(tier, fifelse(is.na(pattern), "", paste0("(", pattern, ")"))), value = as.character(N))])
ra <- fread(file.path(TAB, "rna_DESeq2_paired_tumor_vs_normal.csv")); rb <- fread(file.path(TAB, "rna_DESeq2_fullcohort_age_adjusted.csv"))
out <- rbind(out, data.table(section = "RNA paired", metric = c("genes tested", "FDR<0.05", "FDR<0.05 & |LFC|>=1 up", "FDR<0.05 & |LFC|>=1 down"),
  value = as.character(c(nrow(ra), sum(ra$padj < FDR, na.rm = TRUE), sum(ra$padj < FDR & ra$log2FoldChange >= 1, na.rm = TRUE), sum(ra$padj < FDR & ra$log2FoldChange <= -1, na.rm = TRUE)))))
out <- rbind(out, data.table(section = "RNA full cohort", metric = c("genes tested", "FDR<0.05", "FDR<0.05 & |LFC|>=1"),
  value = as.character(c(nrow(rb), sum(rb$padj < FDR, na.rm = TRUE), sum(rb$padj < FDR & abs(rb$log2FoldChange) >= 1, na.rm = TRUE)))))
v <- file.path(TAB, "validation_direction_summary.csv")
if (file.exists(v)) { vv <- fread(v); out <- rbind(out, vv[, .(section = "Independent validation", metric = paste(cohort, "|", tier),
  value = sprintf("%d/%d same direction (%.1f%%); %d same direction & FDR<0.05; binomial p=%s", same_direction, genes_tested, pct_same_direction, same_direction_and_FDR05, binomial_p_vs_50pct))]) }
c4 <- file.path(TAB, "validation_CPTAC2020_summary.csv")
if (file.exists(c4)) { cc <- fread(c4); out <- rbind(out, cc[, .(section = "CPTAC-BRCA 2020", metric = paste(cohort, fifelse(is.na(tier), "", tier)),
  value = sprintf("genes=%d; median rho=%.3f; %%rho>0 & FDR<0.05=%.1f", genes, median_rho, pct_rho_pos_FDR05))]) }
write_tab(out, "results_numbers.csv")
print(out, nrows = 200)
