###############################################################################
# Add matched TCGA RPPA protein evidence to the methylation/RNA candidates.
# RPPA is antibody-based and has a limited target panel; it is not equivalent
# to deep mass-spectrometry proteomics. Run 01 first.
###############################################################################
options(timeout = 3600)
outdir <- "BRCA_multiomics_results"
dir.create(file.path(outdir, "rds"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "tables"), showWarnings = FALSE, recursive = TRUE)
if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("TCGAbiolinks", ask = FALSE, update = FALSE)
}
if (!requireNamespace("limma", quietly = TRUE)) BiocManager::install("limma", ask = FALSE, update = FALSE)
library(TCGAbiolinks); library(SummarizedExperiment); library(limma)

rds <- file.path(outdir, "rds", "brca_rppa.rds")
if (file.exists(rds)) {
  rppa_obj <- readRDS(rds)
} else {
  q <- GDCquery(project = "TCGA-BRCA", data.category = "Proteome Profiling",
                data.type = "Protein Expression Quantification")
  GDCdownload(q, method = "api", files.per.chunk = 20)
  rppa_obj <- GDCprepare(q)
  saveRDS(rppa_obj, rds)
}

# Convert TCGAbiolinks output to a long table: sample, gene, protein_expression.
if (inherits(rppa_obj, "SummarizedExperiment")) {
  a <- as.matrix(assay(rppa_obj))
  rd <- as.data.frame(rowData(rppa_obj)); cd <- as.data.frame(colData(rppa_obj))
  gene_col <- intersect(c("gene_symbol", "gene", "symbol", "peptide_target"), names(rd))[1]
  if (is.na(gene_col)) stop("RPPA row metadata lacks a gene symbol column. Inspect rowData(rppa_obj) and set gene_col manually.")
  sample_col <- intersect(c("barcode", "sample", "submitter_id", "case_submitter_id"), names(cd))[1]
  sample_ids <- if (!is.na(sample_col)) as.character(cd[[sample_col]]) else colnames(a)
  long <- data.frame(sample = rep(sample_ids, each = nrow(a)),
                     gene = rep(as.character(rd[[gene_col]]), times = ncol(a)),
                     protein_expression = as.vector(a), stringsAsFactors = FALSE)
} else if (is.data.frame(rppa_obj)) {
  d <- as.data.frame(rppa_obj)
  gene_col <- intersect(c("gene_symbol", "gene", "symbol", "peptide_target"), names(d))[1]
  value_col <- intersect(c("protein_expression", "expression", "value"), names(d))[1]
  sample_col <- intersect(c("sample", "barcode", "aliquot_submitter_id", "sample_submitter_id", "case_submitter_id"), names(d))[1]
  if (any(is.na(c(gene_col, value_col, sample_col)))) {
    write.csv(data.frame(column = names(d)), file.path(outdir, "tables", "RPPA_columns_to_review.csv"), row.names = FALSE)
    stop("Could not identify RPPA gene, value, and sample columns. Column names were saved for review.")
  }
  long <- data.frame(sample = as.character(d[[sample_col]]), gene = as.character(d[[gene_col]]),
                     protein_expression = as.numeric(d[[value_col]]), stringsAsFactors = FALSE)
} else stop("Unexpected GDC RPPA object; inspect str(rppa_obj) and adapt the conversion block.")

long <- long[!is.na(long$gene) & long$gene != "" & is.finite(long$protein_expression), ]
long$patient <- substr(long$sample, 1, 12)
stype <- substr(long$sample, 14, 15)
long$group <- ifelse(stype == "01", "Tumor", ifelse(stype == "11", "Normal", NA_character_))
long <- long[!is.na(long$group), ]
# Multiple antibodies can target a gene; average their standardized abundance
# values within gene/sample and retain the antibody-level data separately.
write.csv(long, file.path(outdir, "tables", "RPPA_long_antibody_level.csv"), row.names = FALSE)
gene_long <- aggregate(protein_expression ~ sample + patient + group + gene, data = long, FUN = mean)
wide <- reshape(gene_long[, c("gene", "sample", "protein_expression")],
                idvar = "gene", timevar = "sample", direction = "wide")
rownames(wide) <- wide$gene
wide$gene <- NULL
colnames(wide) <- sub("^protein_expression\\.", "", colnames(wide))
mat <- as.matrix(wide); storage.mode(mat) <- "double"

# Use the same tumour/normal sample-type comparison. RPPA values are relative
# normalized signal; limma tests group differences, not absolute abundance.
sample_meta <- unique(gene_long[, c("sample", "group")])
sample_meta <- sample_meta[match(colnames(mat), sample_meta$sample), ]
design <- model.matrix(~ factor(sample_meta$group, levels = c("Normal", "Tumor")))
fit <- eBayes(lmFit(mat, design), robust = TRUE)
prot <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
prot$gene <- rownames(prot)
write.csv(prot, file.path(outdir, "tables", "RPPA_tumor_vs_normal.csv"), row.names = FALSE)

cand_file <- file.path(outdir, "tables", "prioritized_candidate_genes.csv")
if (file.exists(cand_file)) {
  cand <- read.csv(cand_file, check.names = FALSE)
  merged <- merge(cand, prot[, c("gene", "logFC", "P.Value", "adj.P.Val")],
                  by.x = "symbol", by.y = "gene", all.x = TRUE)
  names(merged)[names(merged) %in% c("logFC", "P.Value", "adj.P.Val")] <-
    c("RPPA_logFC", "RPPA_pvalue", "RPPA_padj")
  merged$RNA_RPPA_direction_concordant <- sign(merged$log2FoldChange) == sign(merged$RPPA_logFC)
  write.csv(merged, file.path(outdir, "tables", "candidate_genes_with_RPPA.csv"), row.names = FALSE)
}
message("RPPA module complete. See tables/RPPA_tumor_vs_normal.csv and candidate_genes_with_RPPA.csv")

















