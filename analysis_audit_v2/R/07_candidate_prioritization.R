###############################################################################
# 07_candidate_prioritization.R  - patient-matched TCGA evidence only
# Prespecified rules (see _config.R thresholds):
#  RNA_DE  : paired DESeq2 FDR<0.05 & |log2FC|>=1 AND full-cohort FDR<0.05, same sign
#  METH_DM : gene-level promoter paired limma FDR<0.05 & |delta beta|>=0.10 AND
#            full-cohort FDR<0.05, same sign
#  OPPOSITE: sign(log2FC) != sign(delta beta)   (hyper-down or hypo-up)
#  INVERSE : purity/PAM50/age-adjusted partial Spearman rho<0, FDR<0.05 (tumours)
#  Tier 1 "convergent"        = RNA_DE & METH_DM & OPPOSITE & INVERSE
#  Tier 1 "CNA-robust" flag   = Tier 1 & CNA-adjusted rho<0, FDR<0.05
#  Tier 2 "RNA + methylation" = RNA_DE & METH_DM & OPPOSITE, not INVERSE
#  "Discordant"               = RNA_DE & METH_DM & same sign (reported, not ranked)
# The candidate list written here is FROZEN before external validation (09).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages(library(data.table))

ra <- fread(file.path(TAB, "rna_DESeq2_paired_tumor_vs_normal.csv"))
rb <- fread(file.path(TAB, "rna_DESeq2_fullcohort_age_adjusted.csv"))
mp <- fread(file.path(TAB, "methylation_promoter_gene_level.csv"))
as <- fread(file.path(TAB, "methylation_expression_association_matched_tumours.csv"))

rna <- merge(ra[, .(gene_id, symbol = gene_name, gene_type, baseMean, lfc_paired = log2FoldChange, lfcSE_paired = lfcSE,
                    p_rna_paired = pvalue, padj_rna_paired = padj)],
             rb[, .(gene_id, lfc_full = log2FoldChange, padj_rna_full = padj)], by = "gene_id", all.x = TRUE)
setorder(rna, symbol, -baseMean); rna <- rna[!duplicated(symbol)]
meth <- merge(as[, .(symbol, promoter_gene_manifest)], mp, by.x = "promoter_gene_manifest", by.y = "gene", all.y = TRUE)
meth[is.na(symbol), symbol := promoter_gene_manifest]
meth <- meth[!duplicated(symbol), .(symbol, promoter_gene_manifest, n_promoter_probes,
  dbeta_paired = delta_beta_paired, p_meth_paired = pvalue_paired, padj_meth_paired = padj_paired,
  dbeta_full = delta_beta_full, padj_meth_full = padj_full)]
asc <- as[, !c("promoter_gene_manifest"), with = FALSE]
d <- merge(rna, meth, by = "symbol", all = TRUE)
d <- merge(d, asc, by = "symbol", all.x = TRUE)

d[, RNA_DE := padj_rna_paired < FDR & abs(lfc_paired) >= RNA_LFC & padj_rna_full < FDR & sign(lfc_full) == sign(lfc_paired)]
d[, METH_DM := padj_meth_paired < FDR & abs(dbeta_paired) >= METH_DB & padj_meth_full < FDR & sign(dbeta_full) == sign(dbeta_paired)]
d[, OPPOSITE := sign(lfc_paired) != sign(dbeta_paired)]
d[, INVERSE := padj_adj < FDR & rho_adj < 0]
for (v in c("RNA_DE", "METH_DM", "OPPOSITE", "INVERSE")) d[is.na(get(v)), (v) := FALSE]
d[, CNA_ROBUST := !is.na(padj_adj_cna) & padj_adj_cna < FDR & rho_adj_cna < 0]
d[, tier := fifelse(RNA_DE & METH_DM & OPPOSITE & INVERSE, "Tier 1: convergent",
            fifelse(RNA_DE & METH_DM & OPPOSITE, "Tier 2: RNA + promoter methylation",
            fifelse(RNA_DE & METH_DM & !OPPOSITE, "Discordant direction",
            fifelse(RNA_DE, "RNA only", fifelse(METH_DM, "Methylation only", "Not prioritised")))))]
d[, pattern := fifelse(dbeta_paired > 0 & lfc_paired < 0, "hypermethylated / down",
               fifelse(dbeta_paired < 0 & lfc_paired > 0, "hypomethylated / up", NA_character_))]
d[tier != "Tier 1: convergent" & tier != "Tier 2: RNA + promoter methylation", pattern := NA_character_]
## ranking inside Tier 1: strongest adjusted inverse association, then |log2FC|
d[, rank_score := fifelse(tier == "Tier 1: convergent", -rho_adj * abs(lfc_paired) * abs(dbeta_paired), NA_real_)]
setorder(d, tier, -rank_score, padj_rna_paired)
d[, evidence_layers_patient_matched := RNA_DE + METH_DM + INVERSE]
write_tab(d, "candidates_patient_matched_all_genes.csv")

t1 <- d[tier == "Tier 1: convergent"]
write_tab(t1, "candidates_tier1_frozen.csv")
counts <- d[, .N, by = .(tier, pattern)][order(tier, pattern)]
write_tab(counts, "candidate_tier_counts.csv"); print(counts)
log_msg("Tier 1:", nrow(t1), "| CNA-robust:", sum(t1$CNA_ROBUST), "| hyper/down:", sum(t1$pattern == "hypermethylated / down", na.rm = TRUE),
        "| hypo/up:", sum(t1$pattern == "hypomethylated / up", na.rm = TRUE))
print(head(t1[, .(symbol, gene_type, lfc_paired, padj_rna_paired, dbeta_paired, padj_meth_paired, rho_raw, rho_adj, padj_adj, rho_adj_cna, CNA_ROBUST)], 25))
writeLines(c(paste("Frozen:", format(Sys.time())), paste("Tier 1 genes:", nrow(t1)),
             paste(t1$symbol, collapse = ", ")), file.path(LOG, "candidate_freeze.txt"))
