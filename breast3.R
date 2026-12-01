###############################################################################
# Differential translation module for matched RNA-seq + Ribo-seq experiments.
#
# Input counts file: genes in rows, libraries in columns; first column gene_id.
# Input sample sheet CSV columns: sample_id, assay (RNA or Ribo), condition,
# replicate_id. replicate_id must identify the same biological replicate across
# its matched RNA and Ribo libraries. Use one condition as Control and one as
# Case (edit below). Do not feed TCGA RNA with unrelated cell-line Ribo-seq.
###############################################################################
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("DESeq2", ask = FALSE, update = FALSE)
}
if (!requireNamespace("AnnotationDbi", quietly = TRUE) || !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(c("AnnotationDbi", "org.Hs.eg.db"), ask = FALSE, update = FALSE)
}
suppressPackageStartupMessages(library(DESeq2))

counts_file <- "data/riboseq_gene_counts.tsv"
samples_file <- "data/riboseq_sample_sheet.csv"
outdir <- "BRCA_multiomics_results/tables"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
control_level <- "Control"
case_level <- "Case"

if (!file.exists(counts_file) || !file.exists(samples_file))
  stop("Add data/riboseq_gene_counts.tsv and data/riboseq_sample_sheet.csv using the documented formats.")
tab <- read.delim(counts_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!"gene_id" %in% names(tab)) names(tab)[1] <- "gene_id"
rownames(tab) <- tab$gene_id; tab$gene_id <- NULL
counts <- as.matrix(tab); storage.mode(counts) <- "integer"
meta <- read.csv(samples_file, stringsAsFactors = FALSE)
needed <- c("sample_id", "assay", "condition", "replicate_id")
if (!all(needed %in% names(meta))) stop("Sample sheet requires: sample_id, assay, condition, replicate_id")
if (!all(meta$sample_id %in% colnames(counts))) stop("Some sample_id values are missing from counts columns.")
counts <- counts[, meta$sample_id, drop = FALSE]
meta <- meta[match(colnames(counts), meta$sample_id), ]
meta$assay <- factor(meta$assay, levels = c("RNA", "Ribo"))
meta$condition <- factor(meta$condition, levels = c(control_level, case_level))
meta$replicate_id <- factor(meta$replicate_id)

# Require a paired RNA/Ribo library for every biological replicate-condition.
pair_tab <- table(meta$replicate_id, meta$condition, meta$assay)
if (any(pair_tab[, , "RNA"] == 0 | pair_tab[, , "Ribo"] == 0))
  stop("Each replicate_id x condition must contain both RNA and Ribo libraries.")
if (nlevels(meta$condition) != 2 || nlevels(meta$assay) != 2)
  stop("Provide exactly two conditions and both RNA and Ribo assay types.")

# Interaction is the difference in condition effect between Ribo and RNA counts,
# i.e. differential translation beyond transcript abundance. replicate_id is a
# paired biological unit nested within condition; its fixed effect blocks the
# matched assay libraries. Keep biological replicate numbers adequate per group.
design <- model.matrix(~ replicate_id + assay + assay:condition, data = meta)
if (qr(design)$rank < ncol(design)) stop("Design matrix is not full rank; inspect replicate and condition coding.")
dds <- DESeqDataSetFromMatrix(countData = counts, colData = meta, design = ~ replicate_id + assay + assay:condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 4, ]
dds <- DESeq(dds, quiet = TRUE)
rn <- resultsNames(dds)
interaction_coef <- grep("assay.*Ribo.*condition.*Case", rn, value = TRUE)
if (length(interaction_coef) != 1) {
  message("Available coefficients: ", paste(rn, collapse = ", "))
  stop("Could not identify the Ribo-by-condition interaction coefficient; inspect factor levels and DESeq2 coefficient names.")
}
res <- as.data.frame(results(dds, name = interaction_coef, alpha = 0.05))
res$gene_id <- rownames(res)
if (all(grepl("^ENSG", res$gene_id))) {
  res$symbol <- AnnotationDbi::mapIds(org.Hs.eg.db,
                                      keys = sub("\\.[0-9]+$", "", res$gene_id), keytype = "ENSEMBL",
                                      column = "SYMBOL", multiVals = "first")
} else res$symbol <- res$gene_id
res$interpretation <- "Differential translation interaction (Ribo condition effect minus RNA condition effect)"
write.csv(res, file.path(outdir, "matched_RNA_RiboSeq_differential_translation.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo_RiboSeq.txt"))
message("Translation module complete. Interpret only after Ribo-seq QC and confirming matched libraries.")
