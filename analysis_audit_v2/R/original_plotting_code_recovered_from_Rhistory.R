###############################################################################
# original_plotting_code_recovered_from_Rhistory.R
# RECORD ONLY - not part of the corrected pipeline and not run by the master.
# The original publication figures in BRCA_multiomics_results/figures and
# plots/ were produced by this code, which existed only in .Rhistory.
# Copied verbatim on 2026-12-01 so the provenance of those figures is kept.
# Note: the Ribo-seq heatmap/volcano used placeholder data and must not be published.
###############################################################################
if (exists("counts") && exists("meta") && exists("res") && "padj" %in% names(res)) {
top_genes <- head(res$gene_id[!is.na(res$padj)], 25)
top_genes <- intersect(top_genes, colnames(counts) |> (\(x) rownames(counts))())
sample_cols <- intersect(meta$sample_id, colnames(counts))
if (length(top_genes) >= 2 && length(sample_cols) >= 2) {
mat_hm <- log2(counts[top_genes, sample_cols, drop = FALSE] + 1)
meta_sub <- meta[match(sample_cols, meta$sample_id), , drop = FALSE]
ann_col <- data.frame(
Assay = meta_sub$assay,
Condition = meta_sub$condition,
row.names = sample_cols
)
pheatmap(
mat_hm,
scale = "row",
annotation_col = ann_col,
show_colnames = FALSE,
fontsize_row = 8,
main = "Top Differentially Translated Genes (Row Z-score)",
filename = file.path(plots_dir, "heatmap_top_translation_genes.png"),
width = 7.5,
height = 6.5
)
}
}
message("Publication plots saved to: ", plots_dir)
###############################################################################
# Publication-ready plots for TCGA-BRCA RPPA outputs in:
#   BRCA_multiomics_results/tables/
###############################################################################
pkgs <- c("ggplot2", "ggrepel")
for (p in pkgs) {
if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({
library(ggplot2)
library(ggrepel)
})
tables_dir <- "BRCA_multiomics_results/tables"
plots_dir  <- "BRCA_multiomics_results/plots/rppa"
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)
rppa_theme <- theme_classic(base_size = 12) +
theme(
plot.title = element_text(face = "bold", size = 14),
plot.subtitle = element_text(size = 10, color = "grey30"),
axis.title = element_text(face = "bold"),
legend.position = "right",
panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
)
save_rppa_fig <- function(plot_obj, name, width = 7.5, height = 5.5) {
ggsave(file.path(plots_dir, paste0(name, ".png")), plot = plot_obj, width = width, height = height, dpi = 300)
ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot = plot_obj, width = width, height = height)
}
# 1. Volcano plot: RPPA Tumor vs. Normal
prot_file <- file.path(tables_dir, "RPPA_tumor_vs_normal.csv")
if (!file.exists(prot_file)) stop("Missing RPPA_tumor_vs_normal.csv in ", tables_dir)
prot <- read.csv(prot_file, stringsAsFactors = FALSE)
if (!"gene" %in% names(prot) && !is.null(rownames(prot))) {
prot$gene <- rownames(prot)
}
prot <- prot[!is.na(prot$logFC) & !is.na(prot$adj.P.Val) & prot$adj.P.Val > 0, ]
prot$neg_log10_fdr <- -log10(prot$adj.P.Val)
prot$regulation <- ifelse(prot$adj.P.Val < 0.05 & prot$logFC > 0.25, "Higher in Tumor",
ifelse(prot$adj.P.Val < 0.05 & prot$logFC < -0.25, "Lower in Tumor", "Not significant"))
top_idx <- head(order(prot$adj.P.Val, -abs(prot$logFC)), min(15, nrow(prot)))
prot$label <- ""
prot$label[top_idx] <- prot$gene[top_idx]
p_volcano <- ggplot(prot, aes(x = logFC, y = neg_log10_fdr, color = regulation)) +
geom_point(alpha = 0.8, size = 2.2) +
geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "grey50") +
geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
geom_text_repel(aes(label = label), max.overlaps = 20, size = 3.2, show.legend = FALSE) +
scale_color_manual(values = c(
"Higher in Tumor" = "#B03A2E",
"Lower in Tumor" = "#1F618D",
"Not significant" = "grey72"
)) +
labs(
title = "TCGA-BRCA RPPA Differential Protein Expression",
subtitle = "limma empirical Bayes (Tumor vs. Normal; FDR < 0.05, |logFC| > 0.25)",
x = "log2 Fold Change (Tumor vs. Normal)",
y = "-log10(Adjusted p-value / FDR)",
color = NULL
) +
rppa_theme
save_rppa_fig(p_volcano, "01_RPPA_volcano_tumor_vs_normal", width = 7.5, height = 5.5)
# 2. Ranked bar plot of top 20 proteins by |logFC| among FDR < 0.05
sig_prot <- prot[prot$adj.P.Val < 0.05, ]
if (nrow(sig_prot) > 0) {
top20 <- head(sig_prot[order(-abs(sig_prot$logFC)), ], min(20, nrow(sig_prot)))
top20$gene <- factor(top20$gene, levels = rev(top20$gene))
top20$dir <- ifelse(top20$logFC >= 0, "Higher in Tumor", "Lower in Tumor")
p_bar <- ggplot(top20, aes(x = logFC, y = gene, fill = dir)) +
geom_col(width = 0.72, alpha = 0.9) +
geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
scale_fill_manual(values = c("Higher in Tumor" = "#B03A2E", "Lower in Tumor" = "#1F618D")) +
labs(
title = "Top Differentially Expressed RPPA Proteins",
subtitle = "Ranked by |log2 Fold Change| (FDR < 0.05)",
x = "log2 Fold Change (Tumor vs. Normal)",
y = NULL,
fill = NULL
) +
rppa_theme
save_rppa_fig(p_bar, "02_RPPA_top20_logFC_barplot", width = 7.2, height = 6)
}
# 3. RNA vs. RPPA candidate concordance plot (if candidate_genes_with_RPPA.csv exists)
cand_file <- file.path(tables_dir, "candidate_genes_with_RPPA.csv")
if (file.exists(cand_file)) {
cand <- read.csv(cand_file, stringsAsFactors = FALSE)
if (all(c("log2FoldChange", "RPPA_logFC") %in% names(cand))) {
c_sub <- cand[!is.na(cand$log2FoldChange) & !is.na(cand$RPPA_logFC), ]
if (nrow(c_sub) > 0) {
c_sub$concordance <- ifelse(sign(c_sub$log2FoldChange) == sign(c_sub$RPPA_logFC),
"Concordant direction", "Discordant direction")
lbl_col <- if ("symbol" %in% names(c_sub)) "symbol" else names(c_sub)[1]
p_conc <- ggplot(c_sub, aes(x = log2FoldChange, y = RPPA_logFC, color = concordance)) +
geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
geom_smooth(method = "lm", se = FALSE, color = "grey35", linewidth = 0.7, linetype = "dashed", inherit.aes = FALSE,
aes(x = log2FoldChange, y = RPPA_logFC)) +
geom_point(size = 2.8, alpha = 0.88) +
geom_text_repel(aes(label = .data[[lbl_col]]), max.overlaps = 20, size = 3, show.legend = FALSE) +
scale_color_manual(values = c("Concordant direction" = "#1E8449", "Discordant direction" = "#D68910")) +
labs(
title = "Candidate Genes: RNA vs. RPPA Protein Fold Change",
subtitle = paste0("Matched genes plotted: n = ", nrow(c_sub)),
x = "RNA log2 Fold Change",
y = "RPPA log2 Fold Change",
color = NULL
) +
rppa_theme
save_rppa_fig(p_conc, "03_RPPA_vs_RNA_candidate_concordance", width = 7.2, height = 5.5)
}
}
}
# 4. Boxplot of Tumor vs. Normal expression for top 6 significant RPPA genes
long_file <- file.path(tables_dir, "RPPA_long_antibody_level.csv")
if (file.exists(long_file) && nrow(sig_prot) > 0) {
long_df <- read.csv(long_file, stringsAsFactors = FALSE)
top6_genes <- head(sig_prot$gene[order(sig_prot$adj.P.Val)], min(6, nrow(sig_prot)))
sub_long <- long_df[long_df$gene %in% top6_genes & long_df$group %in% c("Normal", "Tumor"), ]
if (nrow(sub_long) > 0) {
sub_long$gene <- factor(sub_long$gene, levels = top6_genes)
sub_long$group <- factor(sub_long$group, levels = c("Normal", "Tumor"))
p_box <- ggplot(sub_long, aes(x = group, y = protein_expression, fill = group)) +
geom_boxplot(outlier.size = 0.8, alpha = 0.85, width = 0.6) +
facet_wrap(~ gene, scales = "free_y", ncol = 3) +
scale_fill_manual(values = c("Normal" = "#5DADE2", "Tumor" = "#EC7063")) +
labs(
title = "Top Significant RPPA Targets Across Sample Groups",
subtitle = "Antibody-level normalized signal in Normal vs. Tumor samples",
x = NULL,
y = "Normalized Protein Expression",
fill = "Group"
) +
rppa_theme +
theme(legend.position = "top")
save_rppa_fig(p_box, "04_RPPA_top6_tumor_vs_normal_boxplot", width = 8.5, height = 5.8)
}
}
message("RPPA publication plots saved to: ", plots_dir)
###############################################################################
# Publication-ready figures for TCGA-BRCA RNA-seq + 450K methylation outputs
# saved under BRCA_multiomics_results/tables/ and BRCA_multiomics_results/rds/.
###############################################################################
pkgs <- c("ggplot2", "ggrepel")
for (p in pkgs) {
if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({
library(ggplot2)
library(ggrepel)
})
base_dir    <- "BRCA_multiomics_results"
tables_dir  <- file.path(base_dir, "tables")
rds_dir     <- file.path(base_dir, "rds")
plots_dir   <- file.path(base_dir, "figures", "publication")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)
pub_theme <- theme_classic(base_size = 12) +
theme(
plot.title = element_text(face = "bold", size = 14),
plot.subtitle = element_text(size = 10, color = "grey30"),
axis.title = element_text(face = "bold"),
legend.position = "right",
panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
)
save_pub_fig <- function(plot_obj, name, width = 7.5, height = 5.5) {
ggsave(file.path(plots_dir, paste0(name, ".png")), plot = plot_obj, width = width, height = height, dpi = 300)
ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot = plot_obj, width = width, height = height)
}
# 1. RNA-seq Volcano Plot (Tumor vs. Normal)
rna_file <- file.path(tables_dir, "DESeq2_tumor_vs_normal.csv")
if (file.exists(rna_file)) {
rna <- read.csv(rna_file, stringsAsFactors = FALSE)
rna <- rna[!is.na(rna$log2FoldChange) & !is.na(rna$padj) & rna$padj > 0, ]
if (nrow(rna) > 0) {
rna$neg_log10_padj <- -log10(rna$padj)
rna$status <- ifelse(rna$padj < 0.05 & rna$log2FoldChange > 1, "Up in Tumor",
ifelse(rna$padj < 0.05 & rna$log2FoldChange < -1, "Down in Tumor", "NS"))
lbl_col <- if ("symbol" %in% names(rna)) "symbol" else "ensembl"
top_rna <- head(order(rna$padj, -abs(rna$log2FoldChange)), min(15, nrow(rna)))
rna$label <- ""
rna$label[top_rna] <- ifelse(!is.na(rna[[lbl_col]][top_rna]) & rna[[lbl_col]][top_rna] != "",
rna[[lbl_col]][top_rna], rna$ensembl[top_rna])
p_rna_vol <- ggplot(rna, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
geom_point(alpha = 0.6, size = 1.4) +
geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
geom_text_repel(aes(label = label), max.overlaps = 20, size = 3, show.legend = FALSE) +
scale_color_manual(values = c("Up in Tumor" = "#C0392B", "Down in Tumor" = "#2471A3", "NS" = "grey75")) +
labs(
title = "TCGA-BRCA RNA-seq: Tumor vs. Normal",
subtitle = "DESeq2 differential expression (FDR < 0.05, |log2FC| > 1)",
x = "log2 Fold Change (Tumor / Normal)",
y = "-log10(Adjusted p-value)",
color = NULL
) +
pub_theme
save_pub_fig(p_rna_vol, "01_RNA_volcano_tumor_vs_normal", width = 7.8, height = 5.6)
}
}
# 2. DNA Methylation DMP Volcano Plot (M-value logFC vs. FDR)
dmp_file <- file.path(tables_dir, "limma_DMP_tumor_vs_normal.csv")
if (file.exists(dmp_file)) {
dmp <- read.csv(dmp_file, stringsAsFactors = FALSE)
dmp <- dmp[!is.na(dmp$logFC) & !is.na(dmp$adj.P.Val) & dmp$adj.P.Val > 0, ]
if (nrow(dmp) > 0) {
dmp$neg_log10_fdr <- -log10(dmp$adj.P.Val)
dmp$meth_dir <- ifelse(dmp$adj.P.Val < 0.05 & dmp$logFC > 0.5, "Hypermethylated (M)",
ifelse(dmp$adj.P.Val < 0.05 & dmp$logFC < -0.5, "Hypomethylated (M)", "NS"))
top_dmp <- head(order(dmp$adj.P.Val, -abs(dmp$logFC)), min(12, nrow(dmp)))
dmp$label <- ""
dmp$label[top_dmp] <- ifelse(!is.na(dmp$symbol[top_dmp]) & dmp$symbol[top_dmp] != "",
dmp$symbol[top_dmp], dmp$probe[top_dmp])
p_dmp_vol <- ggplot(dmp, aes(x = logFC, y = neg_log10_fdr, color = meth_dir)) +
geom_point(alpha = 0.5, size = 1.2) +
geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
geom_text_repel(aes(label = label), max.overlaps = 15, size = 2.8, show.legend = FALSE) +
scale_color_manual(values = c(
"Hypermethylated (M)" = "#8E44AD",
"Hypomethylated (M)" = "#16A085",
"NS" = "grey78"
)) +
labs(
title = "TCGA-BRCA 450K Methylation: Tumor vs. Normal",
subtitle = "limma differential methylation on M-values (FDR < 0.05)",
x = "M-value log2 Fold Change (Tumor vs. Normal)",
y = "-log10(Adjusted p-value / FDR)",
color = NULL
) +
pub_theme
save_pub_fig(p_dmp_vol, "02_Methylation_DMP_volcano", width = 7.8, height = 5.6)
}
}
# 3. Promoter Methylation vs. Expression Association (Spearman rho vs. -log10 padj)
assoc_file <- file.path(tables_dir, "promoter_methylation_expression_association.csv")
if (file.exists(assoc_file)) {
assoc <- read.csv(assoc_file, stringsAsFactors = FALSE)
assoc <- assoc[!is.na(assoc$rho) & !is.na(assoc$padj) & assoc$padj > 0, ]
if (nrow(assoc) > 0) {
assoc$neg_log10_padj <- -log10(assoc$padj)
assoc$rel <- ifelse(assoc$padj < 0.05 & assoc$rho < -0.2, "Significant inverse (rho < -0.2)",
ifelse(assoc$padj < 0.05 & assoc$rho > 0.2, "Significant positive (rho > 0.2)", "NS"))
top_neg <- head(assoc[order(assoc$rho), ], min(10, nrow(assoc)))
assoc$label <- ""
assoc$label[match(top_neg$symbol, assoc$symbol)] <- top_neg$symbol
p_assoc <- ggplot(assoc, aes(x = rho, y = neg_log10_padj, color = rel)) +
geom_point(alpha = 0.65, size = 1.6) +
geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", color = "grey50") +
geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
geom_text_repel(aes(label = label), max.overlaps = 15, size = 3, show.legend = FALSE) +
scale_color_manual(values = c(
"Significant inverse (rho < -0.2)" = "#1F618D",
"Significant positive (rho > 0.2)" = "#C0392B",
"NS" = "grey75"
)) +
labs(
title = "Matched Primary Tumours: Promoter Methylation vs. Expression",
subtitle = "Spearman correlation across matched tumour samples",
x = "Spearman Correlation (rho)",
y = "-log10(Adjusted p-value)",
color = NULL
) +
pub_theme
save_pub_fig(p_assoc, "03_Promoter_methylation_expression_rho", width = 7.8, height = 5.6)
}
}
# 4. Prioritized Candidate Genes: RNA log2FC vs. Promoter delta_beta_median
cand_file <- file.path(tables_dir, "prioritized_candidate_genes.csv")
if (file.exists(cand_file)) {
cand <- read.csv(cand_file, stringsAsFactors = FALSE)
c_sub <- cand[!is.na(cand$log2FoldChange) & !is.na(cand$delta_beta_median), ]
if (nrow(c_sub) > 0) {
tier_col <- if ("evidence_tier" %in% names(c_sub)) "evidence_tier" else NULL
top_cand <- head(c_sub[order(c_sub$padj_rna, -abs(c_sub$log2FoldChange)), ], min(15, nrow(c_sub)))
c_sub$label <- ""
c_sub$label[match(top_cand$symbol, c_sub$symbol)] <- top_cand$symbol
if (!is.null(tier_col)) {
p_cand <- ggplot(c_sub, aes(x = delta_beta_median, y = log2FoldChange, color = .data[[tier_col]])) +
geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
geom_point(alpha = 0.75, size = 2.0) +
geom_text_repel(aes(label = label), max.overlaps = 20, size = 3, show.legend = FALSE) +
labs(
title = "Candidate Prioritization: Promoter Methylation vs. RNA",
subtitle = "Median promoter delta-beta vs. DESeq2 RNA log2 fold change",
x = "Median Promoter Delta-Beta (Tumor - Normal)",
y = "RNA log2 Fold Change (Tumor / Normal)",
color = "Evidence Tier"
) +
pub_theme
} else {
p_cand <- ggplot(c_sub, aes(x = delta_beta_median, y = log2FoldChange)) +
geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
geom_point(alpha = 0.75, size = 2.0, color = "#2C3E50") +
geom_text_repel(aes(label = label), max.overlaps = 20, size = 3, show.legend = FALSE) +
labs(
title = "Candidate Prioritization: Promoter Methylation vs. RNA",
x = "Median Promoter Delta-Beta (Tumor - Normal)",
y = "RNA log2 Fold Change (Tumor / Normal)"
) +
pub_theme
}
save_pub_fig(p_cand, "04_Candidate_RNA_vs_promoter_deltabeta", width = 8.2, height = 5.8)
}
}
# 5. Publication RNA-seq PCA Plot (from dds or matched_inputs.rds)
matched_rds <- file.path(rds_dir, "matched_inputs.rds")
if (requireNamespace("DESeq2", quietly = TRUE)) {
if (!exists("dds") && file.exists(matched_rds)) {
dat <- readRDS(matched_rds)
ens <- sub("\\.[0-9]+$", "", rownames(dat$counts))
keep_gene <- grepl("^ENSG", ens)
cnt <- rowsum(dat$counts[keep_gene, , drop = FALSE], group = ens[keep_gene])
dds_tmp <- DESeq2::DESeqDataSetFromMatrix(countData = round(cnt), colData = dat$metadata, design = ~ group)
dds_tmp <- dds_tmp[rowSums(DESeq2::counts(dds_tmp) >= 10) >= 10, ]
dds_tmp <- DESeq2::vst(dds_tmp, blind = TRUE)
pca_df <- DESeq2::plotPCA(dds_tmp, intgroup = "group", returnData = TRUE)
pct <- round(100 * attr(pca_df, "percentVar"))
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = group)) +
geom_point(size = 2.5, alpha = 0.85) +
scale_color_manual(values = c("Normal" = "#2980B9", "Tumor" = "#C0392B")) +
labs(
title = "TCGA-BRCA RNA-seq Principal Component Analysis",
subtitle = "Variance-stabilizing transformation (VST)",
x = paste0("PC1 (", pct[1], "% variance)"),
y = paste0("PC2 (", pct[2], "% variance)"),
color = "Sample Type"
) +
pub_theme
save_pub_fig(p_pca, "05_RNAseq_PCA_tumor_vs_normal", width = 7.2, height = 5.6)
}
}
message("TCGA-BRCA multi-omics publication figures saved to: ", plots_dir)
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
out_file <- "BRCA_multiomics_results/tables/final_integrated_candidate_evidence.csv"
file.exists(out_file)
ev <- read.csv(out_file, stringsAsFactors = FALSE)
dim(ev)
names(ev)
table(ev$evidence_count, useNA = "ifany")
head(ev, 10)
###############################################################################
# Publication-ready summary plots for final_integrated_candidate_evidence.csv
###############################################################################
pkgs <- c("ggplot2", "ggrepel")
for (p in pkgs) {
if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
suppressPackageStartupMessages({
library(ggplot2)
library(ggrepel)
})
tables_dir <- "BRCA_multiomics_results/tables"
plots_dir  <- "BRCA_multiomics_results/figures/integrated"
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)
ev_file <- file.path(tables_dir, "final_integrated_candidate_evidence.csv")
if (!file.exists(ev_file)) stop("Missing final_integrated_candidate_evidence.csv in ", tables_dir)
ev <- read.csv(ev_file, stringsAsFactors = FALSE)
pub_theme <- theme_classic(base_size = 12) +
theme(
plot.title = element_text(face = "bold", size = 14),
plot.subtitle = element_text(size = 10, color = "grey30"),
axis.title = element_text(face = "bold"),
legend.position = "right",
panel.grid.major = element_line(color = "grey92", linewidth = 0.3)
)
save_int_fig <- function(plot_obj, name, width = 7.5, height = 5.5) {
ggsave(file.path(plots_dir, paste0(name, ".png")), plot = plot_obj, width = width, height = height, dpi = 300)
ggsave(file.path(plots_dir, paste0(name, ".pdf")), plot = plot_obj, width = width, height = height)
}
# 1. Distribution of descriptive evidence_count across candidate genes
if ("evidence_count" %in% names(ev)) {
ev_cnt <- ev[!is.na(ev$evidence_count), , drop = FALSE]
if (nrow(ev_cnt) > 0) {
ev_cnt$evidence_factor <- factor(ev_cnt$evidence_count)
p_cnt <- ggplot(ev_cnt, aes(x = evidence_factor, fill = evidence_factor)) +
geom_bar(width = 0.65, alpha = 0.9, show.legend = FALSE) +
scale_fill_brewer(palette = "Set2") +
labs(
title = "Candidate Genes by Multi-Omics Evidence Count",
subtitle = "Descriptive count of significant layers (FDR < 0.05)",
x = "Evidence Count",
y = "Number of Candidate Genes"
) +
pub_theme
save_int_fig(p_cnt, "01_integrated_evidence_count_distribution", width = 6.8, height = 5.2)
}
}
# 2. Top 20 genes ranked by evidence_count and |RNA log2FoldChange|
if (all(c("symbol", "evidence_count", "log2FoldChange") %in% names(ev))) {
top_df <- ev[!is.na(ev$symbol) & ev$symbol != "" & !is.na(ev$log2FoldChange), , drop = FALSE]
if (nrow(top_df) > 0) {
top_df <- head(top_df[order(-top_df$evidence_count, -abs(top_df$log2FoldChange)), ],
min(20, nrow(top_df)))
top_df$symbol <- factor(top_df$symbol, levels = rev(top_df$symbol))
top_df$dir <- ifelse(top_df$log2FoldChange >= 0, "Positive RNA log2FC", "Negative RNA log2FC")
p_top <- ggplot(top_df, aes(x = log2FoldChange, y = symbol, fill = dir)) +
geom_col(width = 0.72, alpha = 0.9) +
geom_vline(xintercept = 0, color = "grey30", linewidth = 0.5) +
scale_fill_manual(values = c("Positive RNA log2FC" = "#C0392B", "Negative RNA log2FC" = "#2471A3")) +
labs(
title = "Top Integrated Candidate Genes",
subtitle = "Ranked by evidence count and absolute RNA log2 fold change",
x = "RNA log2 Fold Change (Tumor / Normal)",
y = NULL,
fill = NULL
) +
pub_theme
save_int_fig(p_top, "02_top20_integrated_candidates_RNA_log2FC", width = 7.5, height = 6.2)
}
}
# 3. RNA vs. RPPA fold change colored by evidence_count (when RPPA_logFC exists)
if (all(c("log2FoldChange", "RPPA_logFC") %in% names(ev))) {
rppa_df <- ev[!is.na(ev$log2FoldChange) & !is.na(ev$RPPA_logFC), , drop = FALSE]
if (nrow(rppa_df) > 0) {
rppa_df$ev_grp <- factor(rppa_df$evidence_count)
lbl_col <- if ("symbol" %in% names(rppa_df)) "symbol" else names(rppa_df)[1]
top_lbl <- head(rppa_df[order(-rppa_df$evidence_count, -abs(rppa_df$log2FoldChange)), ],
min(15, nrow(rppa_df)))
rppa_df$label <- ""
rppa_df$label[match(top_lbl[[lbl_col]], rppa_df[[lbl_col]])] <- top_lbl[[lbl_col]]
p_mult <- ggplot(rppa_df, aes(x = log2FoldChange, y = RPPA_logFC, color = ev_grp)) +
geom_hline(yintercept = 0, linetype = "dotted", color = "grey50") +
geom_vline(xintercept = 0, linetype = "dotted", color = "grey50") +
geom_point(size = 2.6, alpha = 0.85) +
geom_text_repel(aes(label = label), max.overlaps = 20, size = 3, show.legend = FALSE) +
labs(
title = "Integrated RNA vs. RPPA Fold Change",
subtitle = "Colored by descriptive multi-omics evidence count",
x = "RNA log2 Fold Change",
y = "RPPA Protein log2 Fold Change",
color = "Evidence Count"
) +
pub_theme
save_int_fig(p_mult, "03_integrated_RNA_vs_RPPA_by_evidence", width = 7.6, height = 5.6)
}
}
message("Integrated evidence plots saved to: ", plots_dir)
source("~/Desktop/breast_mutiomics/BRCA_multiomics_R_project/breast.R")
source("~/Desktop/breast_mutiomics/BRCA_multiomics_R_project/breast1.R")
source("~/Desktop/breast_mutiomics/BRCA_multiomics_R_project/breast2.R")
source("~/Desktop/breast_mutiomics/BRCA_multiomics_R_project/breast3.R")
