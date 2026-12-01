###############################################################################
# Breast cancer multi-omics gene discovery (TCGA-BRCA)
#
# Aim: find genes with concordant tumour-vs-normal expression and promoter
# methylation changes, then test methylation-expression association in matched
# primary tumours. This is a discovery workflow, not a clinical classifier.
#
# Data: open-access TCGA-BRCA RNA-seq STAR counts + 450K methylation beta values
# from the NCI Genomic Data Commons, retrieved through TCGAbiolinks.
# Ribo-seq is NOT available for these same TCGA patients; translation support
# must be analyzed separately in matched model-system data.
###############################################################################

## 0. Configuration -----------------------------------------------------------
options(timeout = 3600)
set.seed(20261128)
project <- "TCGA-BRCA"
outdir <- "BRCA_multiomics_results"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(outdir, "rds"), showWarnings = FALSE)
dir.create(file.path(outdir, "tables"), showWarnings = FALSE)
dir.create(file.path(outdir, "figures"), showWarnings = FALSE)

## 1. Install/load packages ---------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
cran <- c("data.table", "ggplot2", "pheatmap", "survival", "survminer")
for (p in cran) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
bioc <- c("TCGAbiolinks", "SummarizedExperiment", "DESeq2", "limma",
          "IlluminaHumanMethylation450kanno.ilmn12.hg19", "org.Hs.eg.db",
          "AnnotationDbi", "sva")
for (p in bioc) if (!requireNamespace(p, quietly = TRUE))
  BiocManager::install(p, ask = FALSE, update = FALSE)
invisible(lapply(c(cran, bioc), require, character.only = TRUE))

## 2. Download expression and methylation ------------------------------------
# GDC data availability and metadata can change. Save query objects and prepared
# data so the analysis is reproducible without repeated downloads.
rna_file <- file.path(outdir, "rds", "brca_rna_se.rds")
met_file <- file.path(outdir, "rds", "brca_methylation.rds")

if (!file.exists(rna_file)) {
  q_rna <- GDCquery(project = project,
                    data.category = "Transcriptome Profiling",
                    data.type = "Gene Expression Quantification",
                    workflow.type = "STAR - Counts",
                    sample.type = c("Primary Tumor", "Solid Tissue Normal"))
  GDCdownload(q_rna, method = "api", files.per.chunk = 20)
  rna_se <- GDCprepare(q_rna)
  saveRDS(rna_se, rna_file)
} else rna_se <- readRDS(rna_file)

if (!file.exists(met_file)) {
  q_met <- GDCquery(project = project,
                    data.category = "DNA Methylation",
                    data.type = "Methylation Beta Value",
                    platform = "Illumina Human Methylation 450",
                    sample.type = c("Primary Tumor", "Solid Tissue Normal"))
  GDCdownload(q_met, method = "api", files.per.chunk = 20)
  met_obj <- GDCprepare(q_met)
  saveRDS(met_obj, met_file)
} else met_obj <- readRDS(met_file)

## 3. Helpers and sample harmonization ---------------------------------------
patient_id <- function(x) substr(as.character(x), 1, 12)
sample_type <- function(x) {
  # TCGA barcode sample type is characters 14-15 when a full barcode is present.
  z <- substr(as.character(x), 14, 15)
  ifelse(z == "01", "Tumor", ifelse(z == "11", "Normal", NA_character_))
}
pick_one_per_patient <- function(mat, group_keep = c("Tumor", "Normal")) {
  ids <- colnames(mat); dat <- data.frame(id = ids, patient = patient_id(ids),
                                          group = sample_type(ids))
  dat <- dat[!is.na(dat$group) & dat$group %in% group_keep, , drop = FALSE]
  # Prefer the first aliquot for each patient and sample type; retain one sample.
  dat <- dat[order(dat$patient, dat$group, dat$id), , drop = FALSE]
  dat <- dat[!duplicated(paste(dat$patient, dat$group)), , drop = FALSE]
  mat[, dat$id, drop = FALSE]
}
get_mat <- function(x) {
  if (inherits(x, "SummarizedExperiment")) {
    aa <- SummarizedExperiment::assayNames(x)
    choice <- if ("unstranded" %in% aa) "unstranded" else aa[1]
    return(as.matrix(SummarizedExperiment::assay(x, choice)))
  }
  if (is.matrix(x)) return(x)
  if (is.data.frame(x)) {
    # Some TCGAbiolinks methylation releases are returned as a data.frame with
    # the probe ID in the first column and samples in the remaining columns.
    if (ncol(x) > 1 && !is.numeric(x[[1]])) {
      rn <- as.character(x[[1]])
      x <- x[, -1, drop = FALSE]
      rownames(x) <- rn
    }
    return(as.matrix(data.frame(lapply(x, as.numeric), check.names = FALSE,
                                row.names = rownames(x))))
  }
  stop("Expected a matrix or SummarizedExperiment")
}

counts <- get_mat(rna_se)
betas <- get_mat(met_obj)
storage.mode(counts) <- "integer"
storage.mode(betas) <- "double"
counts <- pick_one_per_patient(counts)
betas <- pick_one_per_patient(betas)
# Match at patient + sample type level. RNA and methylation aliquot suffixes can
# differ even when both assays come from the same TCGA patient/sample type.
sample_key <- function(x) paste(patient_id(x), sample_type(x), sep = "_")
colnames(counts) <- sample_key(colnames(counts))
colnames(betas) <- sample_key(colnames(betas))
if (anyDuplicated(colnames(counts)) || anyDuplicated(colnames(betas)))
  stop("Duplicate patient/sample-type keys remain; resolve aliquot selection manually.")
common_samples <- intersect(colnames(counts), colnames(betas))
if (length(common_samples) < 30) stop("Fewer than 30 shared patient/sample-type keys; inspect GDC sample identifiers.")
counts <- counts[, common_samples, drop = FALSE]
betas <- betas[, common_samples, drop = FALSE]
meta <- data.frame(sample = common_samples,
                   patient = sub("_(Tumor|Normal)$", "", common_samples),
                   group = sub("^.*_", "", common_samples), stringsAsFactors = FALSE)
meta$group <- factor(meta$group, levels = c("Normal", "Tumor"))
write.csv(meta, file.path(outdir, "tables", "matched_sample_manifest.csv"), row.names = FALSE)
saveRDS(list(counts = counts, betas = betas, metadata = meta),
        file.path(outdir, "rds", "matched_inputs.rds"))

## 4. RNA-seq differential expression ----------------------------------------
# Remove non-gene rows and Ensembl version suffixes. STAR count matrices may
# include summary rows; only ENSG rows are retained.
ens <- sub("\\.[0-9]+$", "", rownames(counts))
keep_gene <- grepl("^ENSG", ens)
counts <- counts[keep_gene, , drop = FALSE]
rownames(counts) <- ens[keep_gene]
counts <- rowsum(counts, group = rownames(counts))

dds <- DESeq2::DESeqDataSetFromMatrix(countData = round(counts),
                                      colData = meta, design = ~ group)
dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 10, ]
dds <- DESeq2::DESeq(dds, quiet = TRUE)
res_rna <- as.data.frame(DESeq2::results(dds, contrast = c("group", "Tumor", "Normal"),
                                         alpha = 0.05))
res_rna$ensembl <- rownames(res_rna)
res_rna$symbol <- AnnotationDbi::mapIds(org.Hs.eg.db,
                                        keys = res_rna$ensembl, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
write.csv(res_rna, file.path(outdir, "tables", "DESeq2_tumor_vs_normal.csv"), row.names = FALSE)

## 5. Differential methylation and promoter annotation -----------------------
ann <- getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
probe_ids <- intersect(rownames(betas), rownames(ann))
betas <- betas[probe_ids, , drop = FALSE]
ann <- ann[probe_ids, , drop = FALSE]
# Filter probes with excessive missingness and impute remaining sparse NAs by
# probe median. GDC level-3 beta values are already processed estimates.
betas <- betas[rowMeans(is.na(betas)) <= 0.05, , drop = FALSE]
ann <- ann[rownames(betas), , drop = FALSE]
for (i in seq_len(nrow(betas))) if (anyNA(betas[i, ]))
  betas[i, is.na(betas[i, ])] <- median(betas[i, ], na.rm = TRUE)
design <- model.matrix(~ meta$group)
# Fit on M-values for inference; report the tumour-normal beta difference too.
mvals <- log2(pmax(betas, 1e-6) / pmax(1 - betas, 1e-6))
fit <- limma::eBayes(limma::lmFit(mvals, design), robust = TRUE)
dm <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "P")
dm$probe <- rownames(dm)
dm$delta_beta <- rowMeans(betas[, meta$group == "Tumor", drop = FALSE]) -
  rowMeans(betas[, meta$group == "Normal", drop = FALSE])
dm$symbol <- ann[dm$probe, "UCSC_RefGene_Name"]
dm$region <- ann[dm$probe, "UCSC_RefGene_Group"]
write.csv(dm, file.path(outdir, "tables", "limma_DMP_tumor_vs_normal.csv"), row.names = FALSE)

# Average promoter-associated CpGs by gene. Keep promoter/TSS/first-exon probes.
prom <- grepl("TSS200|TSS1500|5'UTR|1stExon", ann$UCSC_RefGene_Group)
prom_anno <- ann[prom, , drop = FALSE]
prom_betas <- betas[rownames(prom_anno), , drop = FALSE]
probe_gene <- strsplit(as.character(prom_anno$UCSC_RefGene_Name), ";", fixed = TRUE)
gene_beta_rows <- list()
for (i in seq_along(probe_gene)) {
  gs <- unique(trimws(probe_gene[[i]])); gs <- gs[gs != "" & !is.na(gs)]
  for (g in gs) gene_beta_rows[[length(gene_beta_rows) + 1L]] <-
      data.frame(probe = rownames(prom_anno)[i], gene = g)
}
pg <- unique(do.call(rbind, gene_beta_rows))
gene_prom <- do.call(rbind, lapply(split(pg$probe, pg$gene), function(pr) {
  colMeans(prom_betas[unique(pr), , drop = FALSE], na.rm = TRUE)
}))
gene_prom <- as.matrix(gene_prom)
rownames(gene_prom) <- names(split(pg$probe, pg$gene))

## 6. Matched tumour methylation-expression associations ----------------------
# Association is calculated only in patients with BOTH assays in the primary
# tumour. A negative rho is supportive but does not prove methylation causality.
tum <- meta$group == "Tumor"
tum_samples <- meta$sample[tum]
expr_norm <- DESeq2::counts(dds, normalized = TRUE)
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = rownames(expr_norm),
                             keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
expr_by_symbol <- rowsum(expr_norm, group = as.character(sym), na.rm = TRUE)
expr_by_symbol <- expr_by_symbol[rownames(expr_by_symbol) != "NA", , drop = FALSE]
samples_t <- intersect(tum_samples, intersect(colnames(gene_prom), colnames(expr_by_symbol)))
if (length(samples_t) < 30) warning("Small matched tumour set for methylation-expression correlation")
genes <- intersect(rownames(gene_prom), rownames(expr_by_symbol))
assoc <- do.call(rbind, lapply(genes, function(g) {
  x <- as.numeric(gene_prom[g, samples_t]); y <- log2(as.numeric(expr_by_symbol[g, samples_t]) + 1)
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 20) return(NULL)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.frame(symbol = g, n = sum(ok), rho = unname(ct$estimate), pvalue = ct$p.value)
}))
assoc$padj <- p.adjust(assoc$pvalue, method = "BH")
write.csv(assoc, file.path(outdir, "tables", "promoter_methylation_expression_association.csv"), row.names = FALSE)

## 7. Evidence-based candidate prioritization -------------------------------
rna2 <- res_rna[!is.na(res_rna$symbol) & !duplicated(res_rna$symbol), ]
dm_gene <- do.call(rbind, lapply(split(dm, dm$symbol), function(z) {
  z <- z[!is.na(z$symbol) & z$symbol != "", ]
  if (!nrow(z)) return(NULL)
  data.frame(symbol = z$symbol[1], dmp_min_fdr = min(z$adj.P.Val, na.rm = TRUE),
             promoter_dmp_min_fdr = min(z$adj.P.Val[grepl("TSS200|TSS1500|5'UTR|1stExon", z$region)], na.rm = TRUE),
             delta_beta_median = median(z$delta_beta, na.rm = TRUE))
}))
dm_gene$promoter_dmp_min_fdr[!is.finite(dm_gene$promoter_dmp_min_fdr)] <- NA_real_
candidate <- merge(rna2[, c("symbol", "log2FoldChange", "padj")], dm_gene,
                   by = "symbol", all = TRUE)
candidate <- merge(candidate, assoc[, c("symbol", "rho", "padj")],
                   by = "symbol", all = TRUE, suffixes = c("_rna", "_meth_expr"))
candidate$direction_concordant <- with(candidate,
                                       (log2FoldChange > 0 & delta_beta_median < 0) |
                                         (log2FoldChange < 0 & delta_beta_median > 0))
candidate$evidence_tier <- "Exploratory"
candidate$evidence_tier[!is.na(candidate$padj_rna) & candidate$padj_rna < 0.05 &
                          !is.na(candidate$promoter_dmp_min_fdr) & candidate$promoter_dmp_min_fdr < 0.05] <- "RNA + promoter methylation"
candidate$evidence_tier[candidate$evidence_tier == "RNA + promoter methylation" &
                          !is.na(candidate$padj_meth_expr) & candidate$padj_meth_expr < 0.05 &
                          sign(candidate$rho) == -sign(candidate$log2FoldChange)] <- "Convergent: RNA + promoter methylation + inverse association"
candidate <- candidate[order(match(candidate$evidence_tier,
                                   c("Convergent: RNA + promoter methylation + inverse association",
                                     "RNA + promoter methylation", "Exploratory")), candidate$padj_rna), ]
write.csv(candidate, file.path(outdir, "tables", "prioritized_candidate_genes.csv"), row.names = FALSE)

## 8. Diagnostic plots --------------------------------------------------------
pdf(file.path(outdir, "figures", "RNA_volcano.pdf"), width = 8, height = 6)
print(ggplot(res_rna, aes(log2FoldChange, -log10(padj))) + geom_point(alpha=.35, size=.8) +
        geom_hline(yintercept = -log10(.05), linetype=2, color="firebrick") +
        theme_bw() + labs(title="TCGA-BRCA: tumour vs normal RNA-seq", x="log2 fold change", y="-log10 adjusted p"))
dev.off()
pdf(file.path(outdir, "figures", "PCA_RNA.pdf"), width=7, height=6)
vsd <- DESeq2::vst(dds, blind=TRUE)
print(DESeq2::plotPCA(vsd, intgroup="group") + ggtitle("RNA-seq PCA"))
dev.off()

## 9. Report core cohort counts and session ----------------------------------
writeLines(c(paste("TCGA-BRCA matched RNA/methylation samples:", length(common_samples)),
             paste("Tumours:", sum(meta$group == "Tumor")), paste("Normals:", sum(meta$group == "Normal")),
             paste("Matched primary tumours used for methylation-expression association:", length(samples_t)),
             "Warning: sample-type comparisons are observational; tumour purity, subtype, age, batch and other covariates should be added where available."),
           file.path(outdir, "analysis_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))

message("Finished. Inspect tables/prioritized_candidate_genes.csv and all QC before interpretation.")
