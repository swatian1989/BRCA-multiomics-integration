###############################################################################
# Combine TCGA discovery, TCGA RPPA, matched model Ribo-seq and optional CPTAC.
# Only merge data by gene symbol here. Do NOT merge CPTAC samples to TCGA IDs.
###############################################################################
outdir <- "BRCA_multiomics_results/tables"
core_path <- file.path(outdir, "prioritized_candidate_genes.csv")
rppa_path <- file.path(outdir, "RPPA_tumor_vs_normal.csv")
ribo_path <- file.path(outdir, "matched_RNA_RiboSeq_differential_translation.csv")
if (!file.exists(core_path)) stop("Run script 01 first.")
core <- read.csv(core_path, check.names = FALSE)
evidence <- core

if (file.exists(rppa_path)) {
  rp <- read.csv(rppa_path, check.names = FALSE)
  rp <- rp[, intersect(c("gene", "logFC", "adj.P.Val"), names(rp)), drop = FALSE]
  names(rp) <- c("symbol", "RPPA_logFC", "RPPA_padj")[seq_len(ncol(rp))]
  evidence <- merge(evidence, rp, by = "symbol", all.x = TRUE)
  evidence$RPPA_concordant <- with(evidence, sign(log2FoldChange) == sign(RPPA_logFC))
}
if (file.exists(ribo_path)) {
  rb <- read.csv(ribo_path, check.names = FALSE)
  rb <- rb[!is.na(rb$symbol) & rb$symbol != "", ]
  rb <- rb[!duplicated(rb$symbol), , drop = FALSE]
  rb <- rb[, intersect(c("symbol", "log2FoldChange", "padj"), names(rb)), drop = FALSE]
  names(rb) <- c("symbol", "Ribo_interaction_log2FC", "Ribo_interaction_padj")[seq_len(ncol(rb))]
  evidence <- merge(evidence, rb, by = "symbol", all.x = TRUE)
}

# Optional CPTAC validation export: CSV with columns symbol, logFC, padj.
# Analyze CPTAC within its own cohort, then use this only as independent support.
cptac_path <- file.path("data", "CPTAC_protein_validation.csv")
if (file.exists(cptac_path)) {
  cp <- read.csv(cptac_path, check.names = FALSE)
  stopifnot(all(c("symbol", "logFC", "padj") %in% names(cp)))
  cp <- cp[!duplicated(cp$symbol), c("symbol", "logFC", "padj")]
  names(cp) <- c("symbol", "CPTAC_logFC", "CPTAC_padj")
  evidence <- merge(evidence, cp, by = "symbol", all.x = TRUE)
  evidence$CPTAC_concordant <- with(evidence, sign(log2FoldChange) == sign(CPTAC_logFC))
}

# Transparent evidence count, not a trained prediction score.
evidence$evidence_count <- 0L
if ("padj_rna" %in% names(evidence)) evidence$evidence_count <- evidence$evidence_count + as.integer(!is.na(evidence$padj_rna) & evidence$padj_rna < .05)
if ("promoter_dmp_min_fdr" %in% names(evidence)) evidence$evidence_count <- evidence$evidence_count + as.integer(!is.na(evidence$promoter_dmp_min_fdr) & evidence$promoter_dmp_min_fdr < .05)
if ("RPPA_padj" %in% names(evidence)) evidence$evidence_count <- evidence$evidence_count + as.integer(!is.na(evidence$RPPA_padj) & evidence$RPPA_padj < .05)
if ("Ribo_interaction_padj" %in% names(evidence)) evidence$evidence_count <- evidence$evidence_count + as.integer(!is.na(evidence$Ribo_interaction_padj) & evidence$Ribo_interaction_padj < .05)
if ("CPTAC_padj" %in% names(evidence)) evidence$evidence_count <- evidence$evidence_count + as.integer(!is.na(evidence$CPTAC_padj) & evidence$CPTAC_padj < .05)
evidence <- evidence[order(-evidence$evidence_count), ]
write.csv(evidence, file.path(outdir, "final_integrated_candidate_evidence.csv"), row.names = FALSE)
message("Wrote final_integrated_candidate_evidence.csv; evidence_count is descriptive, not a probability or clinical score.")
