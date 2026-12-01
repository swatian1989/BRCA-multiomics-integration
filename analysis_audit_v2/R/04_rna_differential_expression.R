###############################################################################
# 04_rna_differential_expression.R
# DESeq2 tumour vs normal, two prespecified models:
#   A. PRIMARY  - paired: ~ patient + group, patients with both tumour and normal
#   B. SENSITIVITY - full cohort: ~ age + group, all selected samples
# Fixes vs original: pairing/age accounted for, males/FFPE removed, gene
# symbols from GENCODE v36 (the GDC annotation) instead of org.Hs.eg.db, low-
# count filter tied to the smaller group.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(BiocParallel); library(ggplot2) })
register(MulticoreParam(4))

rna <- readRDS(file.path(RDS, "rna_all_counts.rds"))
co  <- readRDS(file.path(RDS, "cohorts.rds"))
genes <- rna$genes[, gene_id_nov := sub("\\.[0-9]+$", "", gene_id)]
s <- co$rna

run_deseq <- function(sd, design, label, min_n) {
  cnt <- rna$counts[, sd$barcode]
  keep <- rowSums(cnt >= 10) >= min_n
  dds <- DESeqDataSetFromMatrix(cnt[keep, ], colData = as.data.frame(sd), design = design)
  dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)
  res <- results(dds, contrast = c("group", "Tumor", "Normal"), alpha = FDR)
  out <- as.data.table(as.data.frame(res), keep.rownames = "gene_id")
  out <- merge(genes[, .(gene_id, gene_name, gene_type)], out, by = "gene_id")
  out[, `:=`(lfc_ci_low = log2FoldChange - 1.96 * lfcSE, lfc_ci_high = log2FoldChange + 1.96 * lfcSE)]
  setorder(out, padj, pvalue)
  log_msg(label, ": samples", ncol(dds), "| genes tested", nrow(out), "| FDR<0.05", sum(out$padj < FDR, na.rm = TRUE),
          "| FDR<0.05 & |LFC|>=1", sum(out$padj < FDR & abs(out$log2FoldChange) >= RNA_LFC, na.rm = TRUE))
  list(dds = dds, res = out)
}

## A. paired --------------------------------------------------------------------
sp <- s[patient %in% co$pairs_rna]
sp[, `:=`(patient = factor(patient), group = factor(group, levels = c("Normal", "Tumor")))]
A <- run_deseq(sp, ~ patient + group, "Paired", min_n = length(co$pairs_rna))
write_tab(A$res, "rna_DESeq2_paired_tumor_vs_normal.csv")

## B. full cohort, age-adjusted -------------------------------------------------
sf <- s[!is.na(age)]
log_msg("full cohort: dropped", nrow(s) - nrow(sf), "samples with missing age")
sf[, `:=`(group = factor(group, levels = c("Normal", "Tumor")), age_z = as.numeric(scale(age)))]
B <- run_deseq(sf, ~ age_z + group, "Full cohort", min_n = sum(sf$group == "Normal"))
write_tab(B$res, "rna_DESeq2_fullcohort_age_adjusted.csv")

## Concordance between models ----------------------------------------------------
m <- merge(A$res[, .(gene_id, gene_name, lfc_paired = log2FoldChange, padj_paired = padj)],
           B$res[, .(gene_id, lfc_full = log2FoldChange, padj_full = padj)], by = "gene_id")
conc <- data.table(
  metric = c("genes in both models", "Pearson r of log2FC", "paired FDR<0.05 & |LFC|>=1",
             "... of which full-cohort FDR<0.05 with same sign"),
  value = c(nrow(m), round(cor(m$lfc_paired, m$lfc_full, use = "complete"), 3),
            sum(m$padj_paired < FDR & abs(m$lfc_paired) >= RNA_LFC, na.rm = TRUE),
            sum(m$padj_paired < FDR & abs(m$lfc_paired) >= RNA_LFC & m$padj_full < FDR &
                sign(m$lfc_paired) == sign(m$lfc_full), na.rm = TRUE)))
write_tab(conc, "rna_model_concordance.csv")
print(conc)

## PCA (full cohort, VST) ----------------------------------------------------------
vsd <- vst(B$dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = "group", returnData = TRUE, ntop = 1000)
pv <- round(100 * attr(pca, "percentVar"), 1)
pca$plate <- sf$plate[match(rownames(pca), sf$barcode)]
fwrite(as.data.table(pca), file.path(TAB, "rna_pca_coordinates.csv"))
g <- ggplot(pca, aes(PC1, PC2, colour = group)) + geom_point(size = 1.2, alpha = .7) +
  scale_colour_manual(values = c(Normal = "#2471A3", Tumor = "#C0392B")) + theme_classic(11) +
  labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2]), colour = NULL,
       title = "TCGA-BRCA RNA-seq PCA (VST, top 1000 genes)",
       subtitle = sprintf("%d tumours, %d normals", sum(sf$group == "Tumor"), sum(sf$group == "Normal")))
ggsave(file.path(FIG, "Fig2A_RNA_PCA.pdf"), g, width = 6, height = 4.6)
ggsave(file.path(FIG, "Fig2A_RNA_PCA.png"), g, width = 6, height = 4.6, dpi = 300)
saveRDS(list(size_factors_full = sizeFactors(B$dds)), file.path(RDS, "rna_de_objects.rds"))
writeLines(capture.output(sessionInfo()), file.path(LOG, "sessionInfo_04.txt"))
