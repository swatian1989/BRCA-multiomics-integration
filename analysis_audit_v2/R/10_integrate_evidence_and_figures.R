###############################################################################
# 10_integrate_evidence_and_figures.R
# 1. Final evidence table with columns grouped by SOURCE (never mixed):
#      TCGA_*   patient-matched TCGA (RNA, methylation, within-tumour association, CNA)
#      RPPA_*   TCGA RPPA (same cohort, antibody panel)
#      EXT_*    independent cohorts (GSE15852, GSE42568, GSE69914, CPTAC-BRCA 2020, METABRIC)
#      MODEL_*  CCLE breast cancer cell lines (cell-model evidence)
#      SURV_*   exploratory prognosis (TCGA PFI; METABRIC RFS/DSS)
# 2. Main figures (figures/main) and supplementary figures (figures/supplementary).
# 3. Main manuscript tables (tables/main_table*.csv).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel); library(cowplot) })
FM <- file.path(FIG, "main"); FS <- file.path(FIG, "supplementary")
dir.create(FM, showWarnings = FALSE); dir.create(FS, showWarnings = FALSE)
rd <- function(f) { p <- file.path(TAB, f); if (file.exists(p)) fread(p) else NULL }
th <- theme_classic(9) + theme(plot.title = element_text(face = "bold", size = 9), plot.subtitle = element_text(size = 7, colour = "grey30"),
                               legend.text = element_text(size = 7), legend.title = element_text(size = 7), strip.background = element_blank(),
                               strip.text = element_text(face = "bold", size = 8))
save2 <- function(p, dir, name, w, h) { ggsave(file.path(dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(dir, paste0(name, ".pdf")), p, width = w, height = h, bg = "white") }
s <- function(x, ref) !is.na(x) & !is.na(ref) & sign(x) == sign(ref)
TIERCOL <- c(`Tier 1` = "#922B21", `Tier 2` = "#5DADE2", Discordant = "#E5A33D", Other = "grey85", `Background (all other genes)` = "grey70")

## ============================================================= evidence table
all <- rd("candidates_patient_matched_all_genes.csv"); co <- readRDS(file.path(RDS, "cohorts.rds"))
cand <- all[tier %in% c("Tier 1: convergent", "Tier 2: RNA + promoter methylation")]
ev <- cand[, .(symbol, tier, pattern, gene_type,
  TCGA_rna_log2FC_paired = lfc_paired, TCGA_rna_FDR_paired = padj_rna_paired, TCGA_rna_log2FC_full = lfc_full, TCGA_rna_FDR_full = padj_rna_full,
  TCGA_promoter_dbeta_paired = dbeta_paired, TCGA_promoter_FDR_paired = padj_meth_paired, TCGA_promoter_dbeta_full = dbeta_full,
  TCGA_n_promoter_probes = n_promoter_probes, TCGA_rho_raw = rho_raw, TCGA_rho_adj = rho_adj, TCGA_rho_adj_FDR = padj_adj,
  TCGA_rho_adj_CNA = rho_adj_cna, TCGA_rho_adj_CNA_FDR = padj_adj_cna, TCGA_CNA_robust = CNA_ROBUST,
  TCGA_rho_LumA = rho_LumA, TCGA_rho_LumB = rho_LumB, TCGA_rho_Basal = rho_Basal, TCGA_rho_Her2 = rho_Her2, TCGA_subtype_heterogeneity_FDR = subtype_Q_padj)]
rp <- rd("rppa_tumor_vs_normal_and_rna_protein.csv")
if (!is.null(rp)) { r <- rp[!is.na(gene) & modified == FALSE][order(pvalue_full)][!duplicated(gene)]
  ev <- merge(ev, r[, .(symbol = gene, RPPA_antibody = antibody, RPPA_log2FC = logFC_full, RPPA_FDR = padj_full,
                        RPPA_rna_protein_rho = rho_rna_protein, RPPA_rna_protein_FDR = padj_rna_protein)], by = "symbol", all.x = TRUE) }
add <- function(ev, v, key, cols, new) { if (is.null(v)) return(ev); x <- v[, c(key, cols), with = FALSE]; setnames(x, c("symbol", new)); merge(ev, x[!duplicated(symbol)], by = "symbol", all.x = TRUE) }
v1 <- rd("validation_GSE15852_paired_expression.csv"); v2 <- rd("validation_GSE42568_expression.csv")
v3a <- rd("validation_GSE69914_cancer_vs_adjacent.csv"); v3b <- rd("validation_GSE69914_cancer_vs_healthy.csv"); v3c <- rd("validation_GSE69914_fieldeffect_adjacent_vs_healthy.csv")
v4 <- rd("validation_CPTAC2020_rna_protein_candidates.csv"); mb <- rd("validation_METABRIC_methylation_expression.csv")
cl <- rd("model_CCLE_breast_methylation_expression.csv"); sv <- rd("survival_tier1_TCGA_METABRIC.csv")
ev <- add(ev, v1, "symbol", c("logFC", "pvalue"), c("EXT_GSE15852_log2FC", "EXT_GSE15852_p"))
ev <- add(ev, v2, "symbol", c("logFC", "pvalue"), c("EXT_GSE42568_log2FC", "EXT_GSE42568_p"))
ev <- add(ev, v3a, "symbol", c("delta_beta", "pvalue"), c("EXT_GSE69914_dbeta_vs_adjacent", "EXT_GSE69914_p_vs_adjacent"))
ev <- add(ev, v3b, "symbol", c("delta_beta", "pvalue", "auc_tcga_direction"), c("EXT_GSE69914_dbeta_vs_healthy", "EXT_GSE69914_p_vs_healthy", "EXT_GSE69914_AUC_vs_healthy"))
ev <- add(ev, v3c, "symbol", c("delta_beta", "pvalue"), c("EXT_GSE69914_fieldeffect_dbeta", "EXT_GSE69914_fieldeffect_p"))
ev <- add(ev, v4, "symbol", c("rho_rna_protein", "pvalue"), c("EXT_CPTAC_rna_protein_rho", "EXT_CPTAC_rna_protein_p"))
ev <- add(ev, mb, "symbol", c("rho_adj", "padj_adj"), c("EXT_METABRIC_rho_adj", "EXT_METABRIC_FDR"))
ev <- add(ev, cl, "symbol", c("rho", "padj"), c("MODEL_CCLE_rho", "MODEL_CCLE_FDR"))
if (!is.null(sv)) ev <- merge(ev, sv[, .(symbol, SURV_TCGA_PFI_HR = TCGA_PFI_HR, SURV_TCGA_PFI_p = TCGA_PFI_p, SURV_METABRIC_RFS_HR = METABRIC_RFS_HR,
                                       SURV_METABRIC_RFS_p = METABRIC_RFS_p, SURV_METABRIC_DSS_HR = METABRIC_DSS_HR, SURV_METABRIC_DSS_p = METABRIC_DSS_p)], by = "symbol", all.x = TRUE)
ev[, MODEL_riboseq := "not available (placeholder file excluded)"]
for (cc in c("EXT_GSE15852_log2FC", "EXT_GSE15852_p", "EXT_GSE42568_log2FC", "EXT_GSE42568_p", "EXT_GSE69914_dbeta_vs_adjacent", "EXT_GSE69914_p_vs_adjacent",
             "EXT_GSE69914_dbeta_vs_healthy", "EXT_GSE69914_p_vs_healthy", "EXT_GSE69914_AUC_vs_healthy", "EXT_GSE69914_fieldeffect_dbeta", "EXT_GSE69914_fieldeffect_p",
             "EXT_CPTAC_rna_protein_rho", "EXT_CPTAC_rna_protein_p", "EXT_METABRIC_rho_adj", "EXT_METABRIC_FDR", "MODEL_CCLE_rho", "MODEL_CCLE_FDR"))
  if (!cc %in% names(ev)) ev[, (cc) := NA_real_]
ev[, n_independent_replications := (s(EXT_GSE15852_log2FC, TCGA_rna_log2FC_paired) & EXT_GSE15852_p < FDR) +
     (s(EXT_GSE42568_log2FC, TCGA_rna_log2FC_paired) & EXT_GSE42568_p < FDR) +
     ((s(EXT_GSE69914_dbeta_vs_adjacent, TCGA_promoter_dbeta_paired) & EXT_GSE69914_p_vs_adjacent < FDR) |
      (s(EXT_GSE69914_dbeta_vs_healthy, TCGA_promoter_dbeta_paired) & EXT_GSE69914_p_vs_healthy < FDR)) +
     (!is.na(EXT_METABRIC_rho_adj) & EXT_METABRIC_rho_adj < 0 & EXT_METABRIC_FDR < FDR) +
     (!is.na(EXT_CPTAC_rna_protein_rho) & EXT_CPTAC_rna_protein_rho > 0 & EXT_CPTAC_rna_protein_p < FDR)]
ev[, n_independent_tested := (!is.na(EXT_GSE15852_p)) + (!is.na(EXT_GSE42568_p)) + (!is.na(EXT_GSE69914_p_vs_adjacent) | !is.na(EXT_GSE69914_p_vs_healthy)) +
     (!is.na(EXT_METABRIC_FDR)) + (!is.na(EXT_CPTAC_rna_protein_p))]
setorder(ev, tier, -TCGA_CNA_robust, -n_independent_replications, TCGA_rho_adj)
write_tab(ev, "final_evidence_table_by_source.csv")

## ============================================================= main tables
t1 <- ev[tier == "Tier 1: convergent"]
f3 <- function(x, d = 2) ifelse(is.na(x), "NA", formatC(x, format = "f", digits = d))
fp <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-4, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 4)))
top <- head(t1[TCGA_CNA_robust == TRUE][order(-n_independent_replications, TCGA_rho_adj)], 20)
mt3 <- top[, .(Gene = symbol, Pattern = sub(" / ", "/", pattern), `RNA log2FC` = f3(TCGA_rna_log2FC_paired), `Promoter delta-beta` = f3(TCGA_promoter_dbeta_paired),
  `Adj. rho` = f3(TCGA_rho_adj), `Adj.+CNA rho` = f3(TCGA_rho_adj_CNA), `METABRIC rho` = f3(EXT_METABRIC_rho_adj),
  `GSE69914 AUC` = f3(EXT_GSE69914_AUC_vs_healthy), `CPTAC RNA-protein rho` = f3(EXT_CPTAC_rna_protein_rho),
  `Independent replications` = paste0(n_independent_replications, "/", n_independent_tested))]
write_tab(mt3, "main_table3_top_candidates.csv")

## Table 4: machine-learning performance (internal CV and external tests)
cvs <- rd("ml_diagnostic_cv_summary.csv"); exs0 <- rd("ml_diagnostic_external_GSE69914.csv")
pin <- rd("ml_prognostic_internal_TCGA_cv.csv"); pex <- rd("ml_prognostic_external_METABRIC.csv")
t4 <- list()
if (!is.null(cvs)) {
  for (i in seq_len(nrow(cvs))) {
    e1 <- exs0[feature_set == cvs$feature_set[i] & model == cvs$model[i] & comparison == "Cancer vs healthy-donor breast"]
    e2 <- exs0[feature_set == cvs$feature_set[i] & model == cvs$model[i] & comparison == "Cancer vs normal-adjacent"]
    t4[[length(t4) + 1]] <- data.table(Task = "Diagnostic (tumour vs normal), promoter methylation", `Feature set` = cvs$feature_set[i], Model = cvs$model[i],
      `TCGA nested CV` = sprintf("AUC %.3f (SD %.3f)", cvs$mean_auc[i], cvs$sd_auc[i]),
      `External test 1` = if (nrow(e1)) sprintf("GSE69914 cancer vs healthy: AUC %.3f (%.3f-%.3f)", e1$auc, e1$ci_low, e1$ci_high) else "not run",
      `External test 2` = if (nrow(e2)) sprintf("GSE69914 cancer vs adjacent: AUC %.3f (%.3f-%.3f)", e2$auc, e2$ci_low, e2$ci_high) else "not run")
  }
}
if (!is.null(pin)) for (m in pin$model) {
  r <- pex[model == m & endpoint == "RFS"]; d <- pex[model == m & endpoint == "DSS"]
  t4[[length(t4) + 1]] <- data.table(Task = "Prognostic (exploratory), Tier 1 expression", `Feature set` = sprintf("Tier 1 genes (%d)", pin$genes[1]), Model = m,
    `TCGA nested CV` = sprintf("PFI C-index %.3f (SD %.3f)", pin[model == m, tcga_cv_c_index_mean], pin[model == m, tcga_cv_c_index_sd]),
    `External test 1` = sprintf("METABRIC RFS: C %.3f; adj. HR/SD %.2f (%.2f-%.2f)", r$c_index_score, r$adj_HR_per_SD, r$HR_low, r$HR_high),
    `External test 2` = sprintf("METABRIC DSS: C %.3f; adj. HR/SD %.2f (%.2f-%.2f)", d$c_index_score, d$adj_HR_per_SD, d$HR_low, d$HR_high))
}
if (length(t4)) write_tab(rbindlist(t4), "main_table4_ml_performance.csv")

## ============================================================= Figure 1: design
fl <- rd("sample_flow.csv"); gf <- function(k) fl[grepl(k, step, fixed = TRUE), n][1]
ry <- seq(5.6, 0.8, length.out = 7)
box <- data.table(
  x = c(1, 1, 1, 3, 3, 3, 3, rep(5, 7)),
  y = c(5, 3.6, 2.2, 5.3, 4.1, 2.9, 1.5, ry),
  lab = c(sprintf("TCGA-BRCA RNA-seq\n%d tumours / %d normals\n(%d paired)", gf("RNA-seq selected: tumours"), gf("RNA-seq selected: normals"), gf("RNA-seq: patients with tumour")),
          sprintf("TCGA-BRCA 450K methylation\n%d tumours / %d normals\n(%d paired)", gf("Methylation selected: tumours"), gf("Methylation selected: normals"), gf("Methylation: patients with tumour")),
          sprintf("Patient-matched tumours\nRNA + methylation: %d\n+ purity, PAM50, age: %d", gf("Patient-matched RNA + methylation: tumours"), gf("Matched tumours with purity")),
          "Paired tumour vs normal\nDESeq2 (RNA), limma (promoter)\n+ full-cohort sensitivity models",
          "Within-tumour association\npartial rho | purity, PAM50, age\n+ copy number; subtype heterogeneity",
          "Cell-type composition\nEpiDISH fractions\n(sensitivity analyses)",
          "Prespecified tiers, frozen\nTier 1 (all tumours)\n+ TNBC subgroup Tier 1",
          "GSE15852, GSE42568\nindependent RNA", "GSE69914\nindependent 450K (+field effect)", "METABRIC\nRRBS + expression, survival, TNBC",
          "CPTAC-BRCA 2020\nRNA-protein coupling", "CCLE breast cell lines\nmethylation-expression", "5-aza-dC-treated cell lines\nGSE22250, GSE71363",
          "Machine learning\nnested CV + external test"),
  fill = c(rep("TCGA patient-matched discovery", 3), rep("Analysis", 4), rep("Independent cohorts", 4), "Cell models", "Cell models", "Machine learning"))
g1 <- ggplot(box) +
  geom_segment(data = data.table(x = c(1.75, 1.75, 1.75, 1.75, 3, 3, 3, rep(3.9, 7)), xend = c(2.1, 2.1, 2.1, 2.1, 3, 3, 3, rep(4.1, 7)),
               y = c(5, 3.6, 2.2, 2.2, 4.98, 3.78, 2.58, rep(1.5, 7)), yend = c(5.3, 5.3, 4.1, 2.9, 4.43, 3.22, 1.83, ry)),
               aes(x = x, xend = xend, y = y, yend = yend), arrow = arrow(length = unit(.12, "cm")), colour = "grey40", linewidth = .35) +
  geom_label(aes(x, y, label = lab, fill = fill), key_glyph = "rect", size = 2.1, label.size = .2, lineheight = .9, label.padding = unit(.18, "lines")) +
  scale_fill_manual(values = c(`TCGA patient-matched discovery` = "#FADBD8", Analysis = "#FCF3CF", `Independent cohorts` = "#D6EAF8",
                               `Cell models` = "#D5F5E3", `Machine learning` = "#E8DAEF"), name = NULL) +
  annotate("text", x = c(1, 3, 5), y = 6.25, label = c("Discovery (same patients)", "Integration", "Replication (no TCGA patients)"), fontface = "bold", size = 2.7) +
  coord_cartesian(xlim = c(0, 6), ylim = c(0.35, 6.4)) + theme_void(9) + theme(legend.position = "bottom")
save2(g1, FM, "Figure1_study_design", 7.4, 5.6)

## ============================================================= Figure 2: tumour vs normal
pca <- rd("rna_pca_coordinates.csv"); pv <- NULL
g2a <- ggplot(pca, aes(PC1, PC2, colour = group)) + geom_point(size = .5, alpha = .6) +
  scale_colour_manual(values = c(Normal = "#2471A3", Tumor = "#C0392B"), name = NULL) +
  labs(title = "RNA-seq PCA (VST, top 1,000 genes)", subtitle = sprintf("%d tumours, %d normals", sum(pca$group == "Tumor"), sum(pca$group == "Normal"))) + th + theme(legend.position = "bottom")
ra <- rd("rna_DESeq2_paired_tumor_vs_normal.csv")
ra[, cls := fifelse(padj < FDR & log2FoldChange >= RNA_LFC, "Up", fifelse(padj < FDR & log2FoldChange <= -RNA_LFC, "Down", "NS"))]
lab <- ra[cls != "NS" & gene_type == "protein_coding"][order(padj)][1:10]
g2b <- ggplot(ra[!is.na(padj)], aes(log2FoldChange, pmin(-log10(padj), 300), colour = cls)) + geom_point(size = .25, alpha = .5) +
  geom_text_repel(data = lab, aes(label = gene_name), size = 2, colour = "black", max.overlaps = 30, segment.size = .2) +
  scale_colour_manual(values = c(Up = "#C0392B", Down = "#2471A3", NS = "grey80"), guide = "none") +
  geom_vline(xintercept = c(-1, 1), linetype = 2, colour = "grey50", linewidth = .3) +
  labs(x = "log2 fold change (tumour / paired normal)", y = "-log10 FDR (capped at 300)", title = "RNA-seq, paired DESeq2",
       subtitle = sprintf("%d pairs; %d up, %d down (FDR<0.05, |log2FC|>=1)", length(co$pairs_rna), sum(ra$cls == "Up"), sum(ra$cls == "Down"))) + th
dm <- fread(file.path(TAB, "methylation_probe_DMP_paired_and_full.csv.gz"), select = c("delta_beta_paired", "padj_paired"))
dm[, cls := fifelse(padj_paired < FDR & delta_beta_paired >= .1, "Hyper", fifelse(padj_paired < FDR & delta_beta_paired <= -.1, "Hypo", "NS"))]
set.seed(2); dmp <- rbind(dm[cls != "NS"][sample(.N, min(.N, 60000))], dm[cls == "NS"][sample(.N, min(.N, 30000))])
g2c <- ggplot(dmp, aes(delta_beta_paired, -log10(padj_paired), colour = cls)) + geom_point(size = .2, alpha = .35) +
  scale_colour_manual(values = c(Hyper = "#8E44AD", Hypo = "#16A085", NS = "grey80"), guide = "none") +
  geom_vline(xintercept = c(-.1, .1), linetype = 2, colour = "grey50", linewidth = .3) +
  labs(x = "delta-beta (tumour - paired normal)", y = "-log10 FDR", title = "CpG methylation, paired limma",
       subtitle = sprintf("%d pairs; %d hyper / %d hypo probes (FDR<0.05, |delta-beta|>=0.1)", length(co$pairs_me), sum(dm$cls == "Hyper"), sum(dm$cls == "Hypo"))) + th
d <- all[!is.na(lfc_paired) & !is.na(dbeta_paired)]
d[, grp := factor(fifelse(tier == "Tier 1: convergent", "Tier 1", fifelse(tier == "Tier 2: RNA + promoter methylation", "Tier 2",
                  fifelse(tier == "Discordant direction", "Discordant", "Other"))), levels = c("Other", "Discordant", "Tier 2", "Tier 1"))]
lab3 <- d[grp == "Tier 1" & CNA_ROBUST == TRUE][order(rho_adj)][1:12]
g2d <- ggplot(d[order(grp)], aes(dbeta_paired, lfc_paired, colour = grp)) + geom_point(size = .35, alpha = .6) +
  scale_colour_manual(values = TIERCOL, name = NULL) + geom_hline(yintercept = 0, colour = "grey50", linewidth = .3) + geom_vline(xintercept = 0, colour = "grey50", linewidth = .3) +
  geom_text_repel(data = lab3, aes(label = symbol), size = 2, colour = "black", max.overlaps = 40, segment.size = .2) +
  labs(x = "Promoter delta-beta (gene level, paired)", y = "RNA log2 fold change (paired)", title = "Promoter methylation vs expression change",
       subtitle = sprintf("%d genes; Tier 1 = %d, Tier 2 = %d, discordant = %d", nrow(d), sum(d$grp == "Tier 1"), sum(d$grp == "Tier 2"), sum(d$grp == "Discordant"))) +
  th + theme(legend.position = "bottom")
save2(plot_grid(g2a, g2b, g2c, g2d, labels = "AUTO", label_size = 11, ncol = 2), FM, "Figure2_tumour_vs_normal", 7.2, 6.4)

## ============================================================= Figure 3: within-tumour association
as <- rd("methylation_expression_association_matched_tumours.csv")
g3a <- ggplot(as, aes(rho_raw, rho_adj)) + geom_bin2d(bins = 70) + scale_fill_gradient(low = "grey85", high = "#1B4F72", trans = "log10", name = "genes") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = .3) + geom_hline(yintercept = 0, colour = "grey50", linewidth = .3) + geom_vline(xintercept = 0, colour = "grey50", linewidth = .3) +
  labs(x = "Raw Spearman rho", y = "Partial rho (purity + PAM50 + age)", title = "Effect of covariate adjustment",
       subtitle = sprintf("%d genes; %d tumours (adjusted n = %d)", nrow(as), as$n_raw[1], as$n_adj[1])) + th
am <- merge(as, all[, .(symbol, tier)], by = "symbol", all.x = TRUE)
am[, grp := factor(fifelse(tier %in% "Tier 1: convergent", "Tier 1", fifelse(tier %in% "Tier 2: RNA + promoter methylation", "Tier 2", "Other")), levels = c("Other", "Tier 2", "Tier 1"))]
g3b <- ggplot(am[!is.na(rho_adj_cna) & grp == "Tier 1"], aes(rho_adj, rho_adj_cna)) + geom_point(size = .5, alpha = .5, colour = "#922B21") +
  geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = .3) + geom_hline(yintercept = 0, colour = "grey50", linewidth = .3) +
  labs(x = "Partial rho (purity + PAM50 + age)", y = "Partial rho + copy number", title = "Copy-number robustness (Tier 1)",
       subtitle = sprintf("%d/%d remain inverse (FDR<0.05)", sum(all$tier == "Tier 1: convergent" & all$CNA_ROBUST), sum(all$tier == "Tier 1: convergent"))) + th
sub <- head(all[tier == "Tier 1: convergent" & CNA_ROBUST == TRUE][order(rho_adj)], 30)
sl <- melt(sub[, .(symbol, LumA = rho_LumA, LumB = rho_LumB, Basal = rho_Basal, Her2 = rho_Her2)], id.vars = "symbol", variable.name = "subtype", value.name = "rho")
sl[, symbol := factor(symbol, levels = rev(sub$symbol))]
g3c <- ggplot(sl, aes(subtype, symbol, fill = rho)) + geom_tile(colour = "white", linewidth = .2) +
  scale_fill_gradient2(low = "#1B4F72", mid = "white", high = "#B03A2E", midpoint = 0, limits = c(-1, 1), name = "partial\nrho") +
  labs(x = NULL, y = NULL, title = "Subtype-specific rho", subtitle = "Top 30 CNA-robust Tier 1;\nadjusted for purity + age") +
  th + theme(axis.text.y = element_text(size = 5.5), axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")
mt <- readRDS(file.path(RDS, "matched_tumour_expr_meth.rds"))
tg <- head(sub$symbol, 4)
pd <- rbindlist(lapply(tg, function(g) data.table(symbol = g, beta = mt$X[g, ], expr = mt$E[g, ])))
pd[, symbol := factor(symbol, levels = tg)]
g3d <- ggplot(pd, aes(beta, expr)) + geom_point(size = .3, alpha = .35, colour = "#1B4F72") +
  geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#C0392B", linewidth = .5) + facet_wrap(~ symbol, scales = "free", ncol = 2) +
  labs(x = "Promoter beta (tumour)", y = "log2 normalised expression", title = "Strongest CNA-robust Tier 1 genes", subtitle = sprintf("%d patient-matched tumours", ncol(mt$X))) + th
save2(plot_grid(plot_grid(g3a, g3b, labels = c("A", "B"), label_size = 11, ncol = 1), g3c, g3d, labels = c("", "C", "D"), label_size = 11, ncol = 3, rel_widths = c(1, .8, 1.1)),
      FM, "Figure3_within_tumour_association", 7.4, 5.2)

## ============================================================= Figure 4: replication
vs <- rd("validation_direction_summary.csv")
g4a <- if (!is.null(vs)) {
  vv <- vs[tier == "Tier 1: convergent"][, cohort := factor(cohort, levels = rev(cohort))]
  vl <- melt(vv[, .(cohort, `Same direction` = pct_same_direction, `Same direction & FDR<0.05` = 100 * same_direction_and_FDR05 / genes_tested)], id.vars = "cohort")
  ggplot(vl, aes(cohort, value, fill = variable)) + geom_col(position = position_dodge(.8), width = .7) + geom_hline(yintercept = 50, linetype = 2, linewidth = .3) +
    scale_fill_manual(values = c("#85C1E9", "#1F618D"), name = NULL) + coord_flip() + labs(x = NULL, y = "% of Tier 1 genes", title = "Independent tumour-normal replication",
    subtitle = "Direction vs TCGA paired estimate; dashed = chance") + th + theme(legend.position = "bottom", legend.direction = "vertical", axis.text.y = element_text(size = 6.5))
} else ggplot() + theme_void()
den <- function(x, val, ttl, sub, xl) ggplot(x, aes(.data[[val]], colour = set)) + geom_density(linewidth = .6, key_glyph = "path") + geom_vline(xintercept = 0, linetype = 2, linewidth = .3) +
  scale_colour_manual(values = TIERCOL, name = NULL) + labs(x = xl, y = "density", title = ttl, subtitle = sub) + th + theme(legend.position = "bottom", legend.direction = "vertical")
g4b <- if (!is.null(mb)) { ms <- rd("validation_METABRIC_summary.csv")
  den(mb, "rho_adj", "METABRIC (independent)", sprintf("%d tumours; partial rho adj. cellularity, subtype, age", ms$n_tumours[1]), "Partial rho") } else ggplot() + theme_void()
g4c <- if (!is.null(v4)) { cs <- rd("validation_CPTAC2020_summary.csv")
  ggplot(v4, aes(tier, rho_rna_protein, fill = tier)) + geom_violin(colour = NA, alpha = .6) + geom_boxplot(width = .12, outlier.size = .3, fill = "white") +
    geom_hline(yintercept = cs$median_rho[1], linetype = 2, colour = "#C0392B", linewidth = .3) + scale_fill_manual(values = c("#922B21", "#5DADE2"), guide = "none") +
    scale_x_discrete(labels = c("Tier 1", "Tier 2")) + labs(x = NULL, y = "Spearman rho, RNA vs protein", title = "CPTAC-BRCA 2020: RNA-protein coupling",
    subtitle = sprintf("Red line: median of all %d quantified genes", cs$genes[1])) + th } else ggplot() + theme_void()
g4d <- if (!is.null(cl)) { cs2 <- rd("model_CCLE_summary.csv")
  den(cl, "rho", "CCLE breast cell lines (model)", sprintf("%d lines; RRBS promoter vs RNA-seq", cs2$n_cell_lines[1]), "Spearman rho") } else ggplot() + theme_void()
save2(plot_grid(g4a, g4b, g4c, g4d, labels = "AUTO", label_size = 11, ncol = 2), FM, "Figure4_independent_and_model_validation", 7.2, 6)

## ============================================================= Figure 5: machine learning
cvf <- rd("ml_diagnostic_cv_folds.csv"); exr <- rd("ml_diagnostic_external_roc_points.csv"); exs <- rd("ml_diagnostic_external_GSE69914.csv")
km <- rd("ml_prognostic_km_points.csv"); pg <- rd("ml_prognostic_external_METABRIC.csv")
if (!is.null(cvf)) {
  g5a <- ggplot(cvf, aes(model, auc, fill = feature_set)) + geom_boxplot(outlier.size = .3, linewidth = .3) +
    scale_fill_manual(values = c("#D6EAF8", "#F5B7B1"), name = NULL) + coord_flip(ylim = c(min(.9, min(cvf$auc)), 1)) +
    labs(x = NULL, y = "AUC (outer folds)", title = "Internal: nested CV (TCGA)", subtitle = "5-fold x 3 repeats; selection inside folds") +
    th + theme(legend.position = "bottom", legend.direction = "vertical")
  ex <- exr[feature_set == "Data-driven (selected in fold)"][, comparison := sub("Cancer vs healthy-donor breast", "vs healthy donors", sub("Cancer vs normal-adjacent", "vs normal-adjacent", comparison))]
  exs2 <- exs[feature_set == "Data-driven (selected in fold)"][, lab := sprintf("%s: %.3f (%.3f-%.3f)", model, auc, ci_low, ci_high)]
  g5b <- ggplot(ex, aes(fpr, tpr, colour = model)) + geom_step(linewidth = .45) + geom_abline(linetype = 2, linewidth = .3) + facet_wrap(~ comparison, ncol = 2) +
    scale_colour_brewer(palette = "Dark2", name = NULL) + labs(x = "1 - specificity", y = "Sensitivity", title = "External: GSE69914 (independent)",
    subtitle = sprintf("Cancer vs healthy / adjacent; elastic-net AUC %.3f / %.3f", exs2[comparison == "Cancer vs healthy-donor breast" & model == "Elastic-net logistic", auc], exs2[comparison == "Cancer vs normal-adjacent" & model == "Elastic-net logistic", auc])) +
    th + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
  pr <- pg[endpoint == "RFS" & model == "Elastic-net Cox"]
  g5c <- ggplot(km[endpoint == "RFS" & model == "Elastic-net Cox"], aes(time, surv, colour = strata)) + geom_step(linewidth = .5) +
    scale_colour_manual(values = c(Low = "#2471A3", High = "#C0392B"), name = "Risk score") + coord_cartesian(xlim = c(0, 300)) +
    labs(x = "Months", y = "Relapse-free survival", title = "External: METABRIC risk score",
         subtitle = sprintf("TCGA-trained elastic-net Cox; adj. HR/SD %.2f (%.2f-%.2f)", pr$adj_HR_per_SD, pr$HR_low, pr$HR_high)) +
    th + theme(legend.position = "bottom")
  cc <- melt(pg[, .(lab = paste(endpoint, model, sep = "\n"), Clinical = c_index_clinical, `Clinical + score` = c_index_clinical_plus_score, `Score alone` = c_index_score)], id.vars = "lab")
  g5d <- ggplot(cc, aes(lab, value, fill = variable)) + geom_col(position = position_dodge(.8), width = .7) + coord_cartesian(ylim = c(.5, max(cc$value) + .03)) +
    scale_fill_manual(values = c("grey70", "#7D3C98", "#D2B4DE"), name = NULL) + labs(x = NULL, y = "Harrell's C-index", title = "METABRIC discrimination",
    subtitle = "Clinical = age + NPI + PAM50/claudin") + th + theme(legend.position = "bottom", axis.text.x = element_text(size = 6))
  save2(plot_grid(g5a, g5b, g5c, g5d, labels = "AUTO", label_size = 11, ncol = 2, rel_heights = c(1, 1)), FM, "Figure6_machine_learning", 7.4, 7)
}

## ============================================================= Figure 6: evidence heatmap
hm <- head(t1[TCGA_CNA_robust == TRUE][order(-n_independent_replications, TCGA_rho_adj)], 30)
if (nrow(hm)) {
  cols <- list(c("TCGA RNA log2FC", "TCGA_rna_log2FC_paired", "TCGA_rna_FDR_paired", 1), c("TCGA promoter delta-beta", "TCGA_promoter_dbeta_paired", "TCGA_promoter_FDR_paired", 1),
    c("TCGA adj. rho", "TCGA_rho_adj", "TCGA_rho_adj_FDR", 1), c("TCGA adj.+CNA rho", "TCGA_rho_adj_CNA", "TCGA_rho_adj_CNA_FDR", 1),
    c("GSE15852 log2FC", "EXT_GSE15852_log2FC", "EXT_GSE15852_p", 2), c("GSE42568 log2FC", "EXT_GSE42568_log2FC", "EXT_GSE42568_p", 2),
    c("GSE69914 delta-beta vs adjacent", "EXT_GSE69914_dbeta_vs_adjacent", "EXT_GSE69914_p_vs_adjacent", 2), c("GSE69914 delta-beta vs healthy", "EXT_GSE69914_dbeta_vs_healthy", "EXT_GSE69914_p_vs_healthy", 2),
    c("METABRIC adj. rho", "EXT_METABRIC_rho_adj", "EXT_METABRIC_FDR", 2), c("CPTAC RNA-protein rho", "EXT_CPTAC_rna_protein_rho", "EXT_CPTAC_rna_protein_p", 2),
    c("CCLE rho (model)", "MODEL_CCLE_rho", "MODEL_CCLE_FDR", 3))
  hl <- rbindlist(lapply(cols, function(cc) if (cc[2] %in% names(hm)) data.table(symbol = hm$symbol, col = cc[1], v = hm[[cc[2]]], p = hm[[cc[3]]], src = cc[4])))
  hl[, z := v / max(abs(v), na.rm = TRUE), by = col]; hl[, sig := ifelse(!is.na(p) & p < FDR, "*", "")]
  hl[, col := factor(col, levels = sapply(cols, `[`, 1))]; hl[, symbol := factor(symbol, levels = rev(hm$symbol))]
  g6 <- ggplot(hl, aes(col, symbol, fill = z)) + geom_tile(colour = "white", linewidth = .25) + geom_text(aes(label = sig), size = 2.6) +
    scale_fill_gradient2(low = "#1B4F72", mid = "white", high = "#B03A2E", midpoint = 0, na.value = "grey92", limits = c(-1, 1), name = "scaled\neffect") +
    geom_vline(xintercept = c(4.5, 10.5), linewidth = .6) +
    annotate("text", x = c(2.5, 7.5, 11), y = nrow(hm) + 1.2, label = c("TCGA (same patients)", "Independent cohorts", "Model"), size = 2.6, fontface = "bold") +
    coord_cartesian(clip = "off", ylim = c(1, nrow(hm) + .5)) + labs(x = NULL, y = NULL, title = "Cross-source evidence for the leading Tier 1 candidates",
    subtitle = "* = FDR<0.05 (TCGA, METABRIC, CCLE) or p<0.05 (other cohorts); grey = not measured. Effects scaled per column.") +
    th + theme(axis.text.x = element_text(angle = 40, hjust = 1, size = 6.5), axis.text.y = element_text(size = 6.5), plot.margin = margin(18, 5, 5, 5))
  save2(g6, FM, "Figure5_evidence_heatmap", 7, 6.8)
}

## ============================================================= Supplementary figures
rb <- rd("rna_DESeq2_fullcohort_age_adjusted.csv")
m <- merge(ra[, .(gene_id, a = log2FoldChange)], rb[, .(gene_id, b = log2FoldChange)], by = "gene_id")
save2(ggplot(m, aes(a, b)) + geom_bin2d(bins = 90) + scale_fill_gradient(low = "grey85", high = "#7B241C", trans = "log10") + geom_abline(linetype = 2) +
  labs(x = "log2FC, paired model", y = "log2FC, full cohort (age-adjusted)", title = "RNA: paired vs full-cohort estimates", subtitle = sprintf("Pearson r = %.3f; %d genes", cor(m$a, m$b), nrow(m))) + th,
  FS, "FigS1_RNA_paired_vs_full", 4.6, 4)
mp <- rd("methylation_promoter_gene_level.csv")
save2(ggplot(mp, aes(delta_beta_paired, delta_beta_full)) + geom_bin2d(bins = 90) + scale_fill_gradient(low = "grey85", high = "#4A235A", trans = "log10") + geom_abline(linetype = 2) +
  labs(x = "Promoter delta-beta, paired", y = "Promoter delta-beta, full cohort", title = "Promoter methylation: paired vs full cohort", subtitle = sprintf("Pearson r = %.3f; %d genes", cor(mp$delta_beta_paired, mp$delta_beta_full), nrow(mp))) + th,
  FS, "FigS2_methylation_paired_vs_full", 4.6, 4)
save2(ggplot(am, aes(rho_adj, colour = grp)) + geom_density(linewidth = .6) + geom_vline(xintercept = 0, linetype = 2) + scale_colour_manual(values = TIERCOL, name = NULL) +
  labs(x = "Partial rho (purity + PAM50 + age)", y = "density", title = "TCGA within-tumour association by tier") + th, FS, "FigS3_TCGA_rho_by_tier", 4.6, 3.6)
if (!is.null(rp)) {
  rr <- rp[modified == FALSE & !is.na(rho_rna_protein)]
  save2(plot_grid(
    ggplot(rp, aes(logFC_full, -log10(padj_full), colour = modified)) + geom_point(size = .8, alpha = .7) + scale_colour_manual(values = c(`FALSE` = "#1F618D", `TRUE` = "#E67E22"), labels = c("total protein", "phospho/modified"), name = NULL) +
      geom_text_repel(data = rp[order(padj_full)][1:12], aes(label = antibody), size = 2, colour = "black", max.overlaps = 30) +
      labs(x = "log2FC (tumour vs normal)", y = "-log10 FDR", title = "TCGA RPPA tumour vs normal") + th + theme(legend.position = "bottom"),
    ggplot(rr, aes(rho_rna_protein)) + geom_histogram(bins = 40, fill = "#1F618D", colour = "white") + geom_vline(xintercept = median(rr$rho_rna_protein), linetype = 2, colour = "#C0392B") +
      labs(x = "Spearman rho (RNA vs RPPA, same tumours)", y = "antibodies", title = "RNA-protein coupling, TCGA RPPA", subtitle = sprintf("%d total-protein antibodies; median %.2f", nrow(rr), median(rr$rho_rna_protein))) + th,
    labels = "AUTO", ncol = 2), FS, "FigS6_RPPA", 7.2, 3.6)
}
go <- rd("enrichment_GO_BP_tier1.csv")
if (!is.null(go) && nrow(go)) {
  gg <- go[order(p)][, head(.SD, 8), by = set]
  gg[, `:=`(term = substr(term, 1, 60), sig = factor(fifelse(fdr < FDR, "FDR < 0.05", "FDR < 0.25"), levels = c("FDR < 0.05", "FDR < 0.25")),
            set = factor(set, levels = c("hyper_down", "hypo_up"), labels = c("Hyper / down", "Hypo / up")))]
  gg[, term := factor(term, levels = unique(rev(term)))]
  save2(ggplot(gg, aes(-log10(p), term, size = overlap, shape = sig, colour = set)) + geom_point(stroke = .8) +
    scale_shape_manual(values = c(`FDR < 0.05` = 16, `FDR < 0.25` = 1), name = NULL) +
    scale_colour_manual(values = c(`Hyper / down` = "#8E44AD", `Hypo / up` = "#16A085"), guide = "none") +
    facet_grid(set ~ ., scales = "free_y", space = "free_y") + labs(x = "-log10 P", y = NULL, size = "genes",
    title = "GO Biological Process over-representation, Tier 1 genes", subtitle = "Top 8 terms per set by P (limma goana; universe = genes with RNA + promoter estimates)") +
    th + theme(axis.text.y = element_text(size = 6.5)), FS, "FigS5_GO_enrichment", 7, 5)
}
imp <- rd("ml_diagnostic_feature_importance.csv")
if (!is.null(imp)) {
  ii <- imp[feature_set == "Data-driven (selected in fold)"][order(-abs(enet_coef))][1:min(.N, 25)][, gene := factor(gene, levels = rev(gene))]
  save2(ggplot(ii, aes(enet_coef, gene, fill = enet_coef > 0)) + geom_col() + scale_fill_manual(values = c(`TRUE` = "#B03A2E", `FALSE` = "#1B4F72"), guide = "none") +
    labs(x = "Elastic-net coefficient (standardised promoter beta)", y = NULL, title = "Diagnostic model: top promoter features", subtitle = "Final model trained on all TCGA samples") + th,
    FS, "FigS9_ML_feature_importance", 4.8, 4.8)
}
if (!is.null(sv)) {
  fs_ <- rbind(sv[, .(symbol, cohort = "TCGA PFI", hr = TCGA_PFI_HR, lo = TCGA_PFI_L, hi = TCGA_PFI_U, p = TCGA_PFI_p)],
               sv[, .(symbol, cohort = "METABRIC RFS", hr = METABRIC_RFS_HR, lo = METABRIC_RFS_L, hi = METABRIC_RFS_U, p = METABRIC_RFS_p)])
  keepg <- sv[order(pmin(TCGA_PFI_p, METABRIC_RFS_p, na.rm = TRUE))][1:min(.N, 20), symbol]
  fs_ <- fs_[symbol %in% keepg][, symbol := factor(symbol, levels = rev(keepg))]
  save2(ggplot(fs_, aes(hr, symbol, colour = cohort)) + geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(.5), size = .2) + geom_vline(xintercept = 1, linetype = 2) +
    scale_x_log10() + scale_colour_manual(values = c(`TCGA PFI` = "#C0392B", `METABRIC RFS` = "#1F618D"), name = NULL) +
    labs(x = "Adjusted HR per SD of expression (log scale)", y = NULL, title = "Exploratory prognostic associations (Tier 1)", subtitle = "20 genes with the smallest p in either cohort") + th + theme(legend.position = "bottom"),
    FS, "FigS8_survival_forest", 5, 5.6)
}
if (!is.null(v3b)) save2(ggplot(v3b, aes(auc_tcga_direction, fill = tier)) + geom_histogram(bins = 30, colour = "white", position = "identity", alpha = .7) +
  scale_fill_manual(values = c("#922B21", "#5DADE2"), name = NULL) + geom_vline(xintercept = .5, linetype = 2) +
  labs(x = "AUC, cancer vs healthy-donor breast (TCGA direction)", y = "genes", title = "GSE69914: single-gene discrimination") + th + theme(legend.position = "bottom"),
  FS, "FigS7_GSE69914_single_gene_AUC", 4.8, 3.8)
orig <- fread(file.path(TAB, "audit_existing_outputs_checks.csv"))
oc <- data.table(analysis = c("Original", "Original", "Corrected", "Corrected"), tier = c("Convergent / Tier 1", "RNA + methylation / Tier 2", "Convergent / Tier 1", "RNA + methylation / Tier 2"),
  n = c(as.integer(sub(" genes", "", orig[check == "Tier: Convergent: RNA + promoter methylation + inverse association", detail])), as.integer(sub(" genes", "", orig[check == "Tier: RNA + promoter methylation", detail])),
        sum(all$tier == "Tier 1: convergent"), sum(all$tier == "Tier 2: RNA + promoter methylation")))
save2(ggplot(oc, aes(tier, n, fill = analysis)) + geom_col(position = position_dodge(.8), width = .7) + geom_text(aes(label = n), position = position_dodge(.8), vjust = -.3, size = 2.5) +
  scale_fill_manual(values = c(Original = "grey60", Corrected = "#1F618D"), name = NULL) + labs(x = NULL, y = "genes", title = "Candidate counts: original vs corrected pipeline",
  subtitle = "Original tiers contained sign and annotation errors (see Supplementary Table S1)") + th + theme(legend.position = "bottom"), FS, "FigS4_original_vs_corrected", 4.8, 3.8)

## ============================================================= Figure 7: demethylation, composition, TNBC
dg1 <- rd("demethylation_GSE22250_genes.csv"); dg2 <- rd("demethylation_GSE71363_genes.csv"); dmech <- rd("demethylation_tier1_per_line_vs_CCLE_methylation.csv")
dsum <- rd("deconvolution_summary.csv"); tsum <- rd("tnbc_summary.csv"); trep <- rd("tnbc_replication_summary.csv"); tt5 <- rd("tnbc_tier1_genes.csv")
if (!is.null(dg1) && !is.null(dsum) && !is.null(trep)) {
  setlev <- c("Tier 1 hyper/down", "Tier 2 hyper/down", "Tier 1 hypo/up", "RNA-only down (no promoter change)", "Background")
  dd <- rbind(dg1[, .(dataset = "GSE22250 (7 lines)", set, logFC)], dg2[, .(dataset = "GSE71363 (MCF7, MDA-MB-231)", set, logFC)])
  dd[, set := factor(sub(" \\(no promoter change\\)", "", set), levels = sub(" \\(no promoter change\\)", "", setlev))]
  g7a <- ggplot(dd, aes(set, logFC, fill = set)) + geom_hline(yintercept = 0, linetype = 2, linewidth = .3) +
    geom_boxplot(outlier.shape = NA, width = .6, linewidth = .3) + coord_cartesian(ylim = c(-1, 1.5)) + facet_wrap(~ dataset) +
    scale_fill_manual(values = c(`Tier 1 hyper/down` = "#922B21", `Tier 2 hyper/down` = "#5DADE2", `Tier 1 hypo/up` = "#F5B041", `RNA-only down` = "#AAB7B8", Background = "grey90"), guide = "none") +
    labs(x = NULL, y = "log2FC, 5-aza-dC vs control", title = "Demethylation re-expression (cell lines)", subtitle = "Gene sets fixed in TCGA before analysis") +
    th + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 6.5))
  dm2 <- dmech[!is.na(ccle_beta)][, meth_class := factor(sub(" \\(.*", "", meth_class), levels = c("unmethylated", "intermediate", "methylated"))]
  g7b <- ggplot(dm2, aes(meth_class, logFC)) + geom_hline(yintercept = 0, linetype = 2, linewidth = .3) + geom_boxplot(outlier.shape = NA, width = .55, fill = "#F2D7D5", linewidth = .3) +
    coord_cartesian(ylim = c(-1, 1.5)) + labs(x = "Promoter methylation of the line (CCLE RRBS)", y = "log2FC, 5-aza-dC vs untreated",
    title = "Induction by line-specific methylation", subtitle = sprintf("GSE22250 Tier 1 hyper/down gene-line pairs (n = %d)", nrow(dm2))) + th
  ds <- copy(dsum)[, pct := as.numeric(sub(".*\\(([0-9.]+)%\\)", "\\1", tier1_retained))][, analysis := sub("Within-tumour association", "Within-tumour", sub("Paired promoter methylation", "Paired methylation", analysis))]
  tc <- tsum[grepl("inverse after Epi", metric)]
  tcn <- sapply(strsplit(tc$value, "/"), function(z) 100 * as.numeric(z[1]) / as.numeric(z[2]))
  ds <- rbind(ds[, .(analysis, pct)], data.table(analysis = c("TNBC Tier 1 hyper/down: + Epi + Fib + age", "TNBC Tier 1 hypo/up: + Epi + Fib + age"), pct = tcn))
  ds[, analysis := factor(analysis, levels = rev(analysis))]
  g7c <- ggplot(ds, aes(pct, analysis)) + geom_col(fill = "#1F618D", width = .65) + geom_text(aes(label = sprintf("%.1f%%", pct)), hjust = -.1, size = 2.3) +
    coord_cartesian(xlim = c(0, 125)) + scale_x_continuous(breaks = c(0, 25, 50, 75, 100)) + labs(x = "% of Tier 1 genes retained", y = NULL, title = "Composition robustness", subtitle = "EpiDISH cell-type fractions") +
    th + theme(axis.text.y = element_text(size = 6))
  mt_ <- trep[grepl("METABRIC", cohort)]; gt_ <- trep[grepl("GSE69914", cohort)]
  rb <- rbind(data.table(cohort = "METABRIC TNBC\n(inverse coupling)", group = c("TNBC Tier 1", "Background"), pct = c(mt_$pct_inverse_tier1, mt_$pct_inverse_background)),
              data.table(cohort = sub("normal-adjacent", "adjacent", sub("healthy donors", "healthy", sub("GSE69914 ER-/PR-/HER2- cancers vs ", "GSE69914 TNBC\nvs ", gt_$cohort))), group = "TNBC Tier 1", pct = gt_$pct_same_direction))
  ntt <- tsum[metric == "TNBC Tier 1 genes", value]; nsp <- tsum[metric == "... TNBC-specific (not overall Tier 1)", value]
  g7d <- ggplot(rb, aes(cohort, pct, fill = group)) + geom_col(position = position_dodge(.8), width = .7) + geom_text(aes(label = sprintf("%.0f", pct)), position = position_dodge(.8), vjust = -.3, size = 2.3) +
    scale_fill_manual(values = c(`TNBC Tier 1` = "#7D3C98", Background = "grey75"), name = NULL) + coord_cartesian(ylim = c(0, 110)) +
    labs(x = NULL, y = "%", title = "TNBC subgroup: independent replication", subtitle = sprintf("TNBC Tier 1 = %s genes (%s not in overall Tier 1)", ntt, nsp)) +
    th + theme(legend.position = "bottom", axis.text.x = element_text(size = 6.5))
  save2(plot_grid(g7a, g7b, g7c, g7d, labels = "AUTO", label_size = 11, ncol = 2, rel_widths = c(1.25, 1)), FM, "Figure7_demethylation_composition_tnbc", 7.6, 7)
}
## Table 5: leading TNBC-specific genes
if (!is.null(tt5)) {
  tm <- rd("tnbc_metabric_association.csv")
  t5 <- tt5[in_overall_tier1 == FALSE][order(rho_tnbc)][1:min(.N, 15)]
  t5[, met := tm$rho[match(symbol, tm$symbol)]][, metp := tm$padj[match(symbol, tm$symbol)]]
  write_tab(t5[, .(Gene = symbol, Pattern = sub(" / ", "/", pattern), `RNA log2FC (TNBC vs normal)` = f3(lfc), `Promoter delta-beta` = f3(dbeta),
    `rho in TNBC` = f3(rho_tnbc), `rho in non-TNBC` = f3(rho_nontnbc), `Heterogeneity FDR` = fp(het_padj),
    `rho after Epi+Fib adj.` = f3(rho_comp), `METABRIC TNBC rho` = f3(met), `METABRIC FDR` = fp(metp))], "main_table5_tnbc_specific_genes.csv")
}
## Supplementary: EpiDISH fractions and TNBC heterogeneity
frx <- rd("deconvolution_EpiDISH_fractions.csv")
if (!is.null(frx)) {
  fl2 <- melt(frx[, .(group, Epi, Fib, IC)], id.vars = "group", variable.name = "cell", value.name = "fraction")
  save2(plot_grid(
    ggplot(fl2, aes(cell, fraction, fill = group)) + geom_boxplot(outlier.size = .3, linewidth = .3) + scale_fill_manual(values = c(Normal = "#2471A3", Tumor = "#C0392B"), name = NULL) +
      labs(x = NULL, y = "EpiDISH fraction", title = "Estimated cell-type fractions (TCGA 450K)") + th + theme(legend.position = "bottom"),
    ggplot(frx[group == "Tumor" & !is.na(purity_CPE)], aes(purity_CPE, Epi)) + geom_point(size = .5, alpha = .5, colour = "#1F618D") + geom_smooth(method = "lm", formula = y ~ x, colour = "#C0392B", linewidth = .5) +
      labs(x = "CPE tumour purity", y = "EpiDISH epithelial fraction", title = "Epithelial fraction vs purity (tumours)",
           subtitle = sprintf("Spearman rho = %.2f", cor(frx[group == "Tumor" & !is.na(purity_CPE)]$Epi, frx[group == "Tumor" & !is.na(purity_CPE)]$purity_CPE, method = "spearman"))) + th,
    labels = "AUTO", ncol = 2), FS, "FigS10_EpiDISH_fractions", 7.2, 3.6)
}
if (!is.null(tt5)) {
  save2(ggplot(tt5, aes(rho_nontnbc, rho_tnbc, colour = in_overall_tier1)) + geom_abline(linetype = 2) + geom_point(size = 1.1, alpha = .8) +
    scale_colour_manual(values = c(`TRUE` = "#922B21", `FALSE` = "#7D3C98"), labels = c(`TRUE` = "also overall Tier 1", `FALSE` = "TNBC-specific"), name = NULL) +
    geom_text_repel(data = tt5[in_overall_tier1 == FALSE][order(rho_tnbc)][1:10], aes(label = symbol), size = 2.2, colour = "black", max.overlaps = 30) +
    labs(x = "Partial rho, non-TNBC tumours", y = "Partial rho, TNBC tumours", title = "TNBC Tier 1 genes: association in TNBC vs non-TNBC",
         subtitle = "Adjusted for purity and age; dashed line = equal association") + th + theme(legend.position = "bottom"), FS, "FigS11_TNBC_heterogeneity", 5, 4.6)
}
log_msg("figures written to", FM, "and", FS)
