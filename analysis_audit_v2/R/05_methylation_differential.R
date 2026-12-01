###############################################################################
# 05_methylation_differential.R
# limma on M-values (inference) with beta differences (effect size), two models:
#   A. PRIMARY  - paired: ~ patient + group (patients with tumour + normal)
#   B. SENSITIVITY - full cohort: ~ age + group
# at probe level and at GENE-LEVEL PROMOTER level (mean promoter beta per gene,
# gene-specific promoter assignment from script 02). The gene-level promoter
# test replaces the original "minimum probe FDR per gene", which inflates
# evidence for genes with many probes.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(limma); library(data.table); library(ggplot2) })

me <- readRDS(file.path(RDS, "methylation_qc.rds"))
co <- readRDS(file.path(RDS, "cohorts.rds"))
s  <- me$samples
to_m <- function(b) log2(pmin(pmax(b, 1e-3), 1 - 1e-3) / (1 - pmin(pmax(b, 1e-3), 1 - 1e-3)))

fit_chunks <- function(B, design, chunk = 40000) {
  idx <- split(seq_len(nrow(B)), ceiling(seq_len(nrow(B)) / chunk))
  fits <- lapply(idx, function(i) lmFit(to_m(B[i, , drop = FALSE]), design))
  f <- fits[[1]]                       # combine chunk fits explicitly
  for (nm in c("coefficients", "stdev.unscaled")) f[[nm]] <- do.call(rbind, lapply(unname(fits), `[[`, nm))
  for (nm in c("sigma", "df.residual", "Amean")) f[[nm]] <- unlist(lapply(unname(fits), `[[`, nm))
  names(f$sigma) <- names(f$df.residual) <- names(f$Amean) <- rownames(f$coefficients)
  eBayes(f, robust = TRUE)
}
delta_full <- function(B, grp) rowMeans(B[, grp == "Tumor", drop = FALSE]) - rowMeans(B[, grp == "Normal", drop = FALSE])
delta_paired <- function(B, sd) {
  t <- sd[group == "Tumor"][order(patient)]; n <- sd[group == "Normal"][order(patient)]
  stopifnot(identical(t$patient, n$patient))
  rowMeans(B[, t$col, drop = FALSE] - B[, n$col, drop = FALSE])
}
tidy <- function(fit, coef, delta, id) {
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none", confint = TRUE)
  out <- data.table(id = rownames(tt), logFC_M = tt$logFC, CI_L = tt$CI.L, CI_R = tt$CI.R,
                    t = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val, delta_beta = delta[rownames(tt)])
  setnames(out, "id", id); setorder(out, pvalue); out
}

s[, col := seq_len(.N)]
## A. paired --------------------------------------------------------------------
sp <- s[patient %in% co$pairs_me]
dA <- model.matrix(~ factor(patient) + factor(group, levels = c("Normal", "Tumor")), sp)
cA <- ncol(dA)
fitA <- fit_chunks(me$betas[, sp$col], dA)
probeA <- tidy(fitA, cA, delta_paired(me$betas, sp), "probe")
promA_fit <- eBayes(lmFit(to_m(me$promoter[, sp$col]), dA), robust = TRUE)
promA <- tidy(promA_fit, cA, delta_paired(me$promoter, sp), "gene")
rm(fitA, promA_fit); invisible(gc())

## B. full cohort, age-adjusted ---------------------------------------------------
sf <- s[!is.na(age)]
dB <- model.matrix(~ scale(age) + factor(group, levels = c("Normal", "Tumor")), sf)
cB <- ncol(dB)
fitB <- fit_chunks(me$betas[, sf$col], dB)
probeB <- tidy(fitB, cB, delta_full(me$betas[, sf$col], sf$group), "probe")
promB_fit <- eBayes(lmFit(to_m(me$promoter[, sf$col]), dB), robust = TRUE)
promB <- tidy(promB_fit, cB, delta_full(me$promoter[, sf$col], sf$group), "gene")
rm(fitB, promB_fit); invisible(gc())

## Annotate and write ------------------------------------------------------------
pa <- as.data.table(me$probe_annot, keep.rownames = "probe")
probe <- merge(probeA, probeB, by = "probe", suffixes = c("_paired", "_full"))
probe <- merge(probe, pa, by = "probe", all.x = TRUE)
setorder(probe, pvalue_paired)
data.table::fwrite(probe, file.path(TAB, "methylation_probe_DMP_paired_and_full.csv.gz"))
prom <- merge(promA, promB, by = "gene", suffixes = c("_paired", "_full"))
prom[, n_promoter_probes := me$promoter_n_probes[gene]]
setorder(prom, pvalue_paired)
write_tab(prom, "methylation_promoter_gene_level.csv")

summ <- data.table(
  metric = c("paired patients", "full-cohort samples (tumour/normal)", "probes tested",
    "probes paired FDR<0.05", "probes paired FDR<0.05 & |dbeta|>=0.1", "probes paired FDR<0.05 & |dbeta|>=0.2",
    "... hyper (dbeta>=0.1)", "... hypo (dbeta<=-0.1)",
    "probes full-cohort FDR<0.05 & |dbeta|>=0.1",
    "promoter genes tested", "promoter genes paired FDR<0.05 & |dbeta|>=0.1",
    "... hypermethylated", "... hypomethylated", "promoter genes full-cohort FDR<0.05 & |dbeta|>=0.1"),
  value = c(length(co$pairs_me), sprintf("%d/%d", sum(sf$group == "Tumor"), sum(sf$group == "Normal")), nrow(probe),
    sum(probe$padj_paired < FDR), sum(probe$padj_paired < FDR & abs(probe$delta_beta_paired) >= .1),
    sum(probe$padj_paired < FDR & abs(probe$delta_beta_paired) >= .2),
    sum(probe$padj_paired < FDR & probe$delta_beta_paired >= .1), sum(probe$padj_paired < FDR & probe$delta_beta_paired <= -.1),
    sum(probe$padj_full < FDR & abs(probe$delta_beta_full) >= .1),
    nrow(prom), sum(prom$padj_paired < FDR & abs(prom$delta_beta_paired) >= METH_DB),
    sum(prom$padj_paired < FDR & prom$delta_beta_paired >= METH_DB), sum(prom$padj_paired < FDR & prom$delta_beta_paired <= -METH_DB),
    sum(prom$padj_full < FDR & abs(prom$delta_beta_full) >= METH_DB)))
write_tab(summ, "methylation_summary.csv"); print(summ)

## Figure: probe-level volcano (paired) --------------------------------------------
pl <- probe[, .(delta_beta_paired, padj_paired, Relation_to_Island)]
pl[, cls := fifelse(padj_paired < FDR & delta_beta_paired >= .1, "Hyper",
             fifelse(padj_paired < FDR & delta_beta_paired <= -.1, "Hypo", "NS"))]
set.seed(2); pl <- rbind(pl[cls != "NS"], pl[cls == "NS"][sample(.N, min(.N, 40000))])
g <- ggplot(pl, aes(delta_beta_paired, -log10(padj_paired), colour = cls)) +
  geom_point(size = .3, alpha = .4) + scale_colour_manual(values = c(Hyper = "#8E44AD", Hypo = "#16A085", NS = "grey75")) +
  geom_vline(xintercept = c(-.1, .1), linetype = 2, colour = "grey40") + geom_hline(yintercept = -log10(FDR), linetype = 2, colour = "grey40") +
  theme_classic(11) + labs(x = "Delta beta (tumour - paired normal)", y = "-log10 FDR", colour = NULL,
    title = "CpG methylation, paired tumour vs normal",
    subtitle = sprintf("%d patients; limma on M-values with patient blocking; non-significant probes subsampled for plotting", length(co$pairs_me)))
ggsave(file.path(FIG, "Fig3A_methylation_probe_volcano.png"), g, width = 6.4, height = 4.8, dpi = 300)
writeLines(capture.output(sessionInfo()), file.path(LOG, "sessionInfo_05.txt"))
