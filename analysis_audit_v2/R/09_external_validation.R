###############################################################################
# 09_external_validation.R - INDEPENDENT cohorts only (no TCGA patients)
# Uses the candidate list frozen by script 07 (Tier 1 = primary, Tier 2 =
# secondary). Direction is judged against the TCGA paired estimates.
#   GSE15852  - 43 paired tumour/normal, Affymetrix U133A (MAS5 -> log2), paired limma
#   GSE42568  - 104 tumours vs 17 normal breast, U133 Plus 2 (GC-RMA), limma
#   GSE69914  - 450K: cancer (status 2) vs normal-adjacent (1) and vs healthy
#               donors (0); gene-level promoter beta, limma on M-values
#   CPTAC-BRCA 2020 - 122 tumours; within-tumour RNA-protein Spearman
# No CPTAC or GEO sample is linked to any TCGA patient.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(limma); library(GEOquery) })
geo <- file.path(EXT, "geo")

all <- fread(file.path(TAB, "candidates_patient_matched_all_genes.csv"))
cand <- all[tier %in% c("Tier 1: convergent", "Tier 2: RNA + promoter methylation"),
            .(symbol, tier, pattern, lfc_paired, dbeta_paired, promoter_gene_manifest)]
log_msg("candidates to validate: Tier 1", sum(cand$tier == "Tier 1: convergent"), "| Tier 2", sum(cand$tier != "Tier 1: convergent"))

read_annot <- function(f) {
  l <- readLines(gzfile(f)); b <- grep("^!platform_table_begin", l); e <- grep("^!platform_table_end", l)
  a <- fread(text = l[(b + 1):(e - 1)], sep = "\t", quote = "", select = c("ID", "Gene symbol"))
  setnames(a, c("probe", "symbol")); a[symbol != "" & !grepl("///", symbol)]
}
collapse <- function(X, annot) {
  a <- annot[probe %in% rownames(X)]; X <- X[a$probe, , drop = FALSE]
  o <- order(a$symbol, -rowMeans(X, na.rm = TRUE)); X <- X[o, ]; s <- a$symbol[o]
  X <- X[!duplicated(s), ]; rownames(X) <- s[!duplicated(s)]; X
}
summarise_validation <- function(v, label, effect_col, ref_col) {
  v <- v[!is.na(get(effect_col))]
  v[, concordant := sign(get(effect_col)) == sign(get(ref_col))]
  v[, padj_within_candidates := p.adjust(pvalue, "BH"), by = tier]
  rbindlist(lapply(split(v, v$tier), function(z) {
    bt <- binom.test(sum(z$concordant), nrow(z), 0.5)
    data.table(cohort = label, tier = z$tier[1], genes_tested = nrow(z),
      same_direction = sum(z$concordant), pct_same_direction = round(100 * mean(z$concordant), 1),
      same_direction_and_FDR05 = sum(z$concordant & z$padj_within_candidates < FDR),
      binomial_p_vs_50pct = signif(bt$p.value, 3))
  }))
}

## GSE15852: paired arrays --------------------------------------------------------------
e1 <- getGEO(filename = file.path(geo, "GSE15852_series_matrix.txt.gz"), getGPL = FALSE, returnType = "ExpressionSet")
X1 <- log2(pmax(exprs(e1), 1)); p1 <- pData(e1)
grp1 <- ifelse(grepl("^Cancer", p1$title), "Tumor", "Normal"); pair1 <- sub("[NT]$", "", sub("^(Normal|Cancer) ", "", p1$title))
X1 <- collapse(X1, read_annot(file.path(geo, "GPL96.annot.gz")))
f1 <- eBayes(lmFit(X1, model.matrix(~ factor(pair1) + factor(grp1, levels = c("Normal", "Tumor")))))
r1 <- topTable(f1, coef = ncol(f1$design), number = Inf, sort.by = "none")
v1 <- merge(cand, data.table(symbol = rownames(r1), logFC = r1$logFC, pvalue = r1$P.Value, padj_genomewide = r1$adj.P.Val), by = "symbol")
log_msg("GSE15852:", sum(grp1 == "Tumor"), "tumours,", sum(grp1 == "Normal"), "normals,", length(unique(pair1)), "pairs")

## GSE42568: tumours vs normal breast ------------------------------------------------------
e2 <- getGEO(filename = file.path(geo, "GSE42568_series_matrix.txt.gz"), getGPL = FALSE, returnType = "ExpressionSet")
X2 <- exprs(e2); p2 <- pData(e2)
tis <- p2[["tissue:ch1"]]; grp2 <- ifelse(grepl("normal", tis, ignore.case = TRUE), "Normal", "Tumor")
X2 <- collapse(X2, read_annot(file.path(geo, "GPL570.annot.gz")))
f2 <- eBayes(lmFit(X2, model.matrix(~ factor(grp2, levels = c("Normal", "Tumor")))))
r2 <- topTable(f2, coef = 2, number = Inf, sort.by = "none")
v2 <- merge(cand, data.table(symbol = rownames(r2), logFC = r2$logFC, pvalue = r2$P.Value, padj_genomewide = r2$adj.P.Val), by = "symbol")
log_msg("GSE42568:", sum(grp2 == "Tumor"), "tumours,", sum(grp2 == "Normal"), "normals")

## GSE69914: 450K, candidate promoter probes streamed from the series matrix ------------------
mf <- file.path(geo, "GSE69914_series_matrix.txt.gz")
v3a <- v3b <- v3c <- NULL
if (file.exists(mf)) {
  me <- readRDS(file.path(RDS, "methylation_qc.rds")); pp <- me$promoter_pairs; rm(me); invisible(gc())
  pp <- pp[gene %in% cand$promoter_gene_manifest]
  pf <- file.path(geo, "GSE69914_candidate_probe_ids.txt")
  old_ids <- if (file.exists(pf)) readLines(pf) else character()
  new_ids <- unique(pp$probe); writeLines(new_ids, pf)
  out <- file.path(geo, "GSE69914_candidate_probes.tsv")
  if (!file.exists(out) || !setequal(old_ids, new_ids)) {   # re-extract if the frozen candidate list changed
    cmd <- sprintf("gzip -dc '%s' | awk -v pf='%s' 'BEGIN{while((getline l < pf)>0) k[\"\\\"\" l \"\\\"\"]=1} /^\"ID_REF\"/{print;next} ($1 in k){print}' > '%s'", mf, pf, out)
    system(cmd)
  }
  hdr <- system(sprintf("gzip -dc '%s' | head -100 | grep '^!Sample_characteristics_ch1'", mf), intern = TRUE)
  st_line <- hdr[grepl("status\\(", hdr)]
  status <- as.integer(sub(".*: *", "", gsub('"', "", strsplit(st_line, "\t")[[1]][-1])))
  B <- fread(out); ids <- B[[1]]; B <- as.matrix(B[, -1]); rownames(B) <- ids
  log_msg("GSE69914:", nrow(B), "candidate promoter probes;", ncol(B), "samples; status counts", paste(names(table(status)), table(status), collapse = " "))
  pp <- pp[probe %in% rownames(B)]
  G <- t(vapply(split(pp$probe, pp$gene), function(pr) colMeans(B[pr, , drop = FALSE], na.rm = TRUE), numeric(ncol(B))))
  toM <- function(b) { b <- pmin(pmax(b, 1e-3), 1 - 1e-3); log2(b / (1 - b)) }
  test3 <- function(case, ref) {
    keep <- status %in% c(case, ref)
    g <- factor(ifelse(status[keep] %in% case, "Case", "Ref"), levels = c("Ref", "Case"))
    Gk <- G[, keep]; ok <- rowSums(is.na(Gk)) == 0
    f <- eBayes(lmFit(toM(Gk[ok, ]), model.matrix(~ g)))
    tt <- topTable(f, coef = 2, number = Inf, sort.by = "none")
    db <- rowMeans(Gk[ok, g == "Case"]) - rowMeans(Gk[ok, g == "Ref"])
    auc <- apply(Gk[ok, ], 1, function(b) { r <- rank(b); n1 <- sum(g == "Case"); n0 <- sum(g == "Ref")
      (sum(r[g == "Case"]) - n1 * (n1 + 1) / 2) / (n1 * n0) })
    d <- data.table(promoter_gene_manifest = rownames(tt), delta_beta = db, logFC_M = tt$logFC, pvalue = tt$P.Value,
                    auc_case_higher = auc, n_case = sum(g == "Case"), n_ref = sum(g == "Ref"))
    d <- merge(cand, d, by = "promoter_gene_manifest")
    d[, auc_tcga_direction := fifelse(dbeta_paired > 0, auc_case_higher, 1 - auc_case_higher)]
    d
  }
  v3a <- test3(2, 1)   # cancer vs normal-adjacent
  v3b <- test3(2, 0)   # cancer vs healthy donors
  v3c <- test3(1, 0)   # field effect: normal-adjacent vs healthy donors
} else log_msg("GSE69914 matrix not present; methylation validation skipped")

## CPTAC-BRCA 2020: within-tumour RNA-protein ------------------------------------------------
cp <- file.path(EXT, "cbioportal_brca_cptac_2020")
pr <- fread(file.path(cp, "data_protein_quantification.txt"))
pr[, symbol := sub("\\|.*", "", Composite.Element.REF)]
pr <- pr[!duplicated(symbol)]
PM <- as.matrix(pr[, !c("Composite.Element.REF", "symbol")]); rownames(PM) <- pr$symbol
rn <- fread(file.path(cp, "data_mrna_seq_fpkm.txt")); rn <- rn[!duplicated(Hugo_Symbol)]
RM <- as.matrix(rn[, -1]); rownames(RM) <- rn$Hugo_Symbol
sm <- intersect(colnames(PM), colnames(RM))
gg <- intersect(rownames(PM), rownames(RM))
rp <- rbindlist(lapply(gg, function(g) {
  x <- RM[g, sm]; y <- PM[g, sm]; ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 30) return(NULL)
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  data.table(symbol = g, n = sum(ok), rho_rna_protein = unname(ct$estimate), pvalue = ct$p.value)
}))
rp[, padj_genomewide := p.adjust(pvalue, "BH")]
v4 <- merge(cand, rp, by = "symbol")
v4[, padj_within_candidates := p.adjust(pvalue, "BH"), by = tier]
cptac_ref <- data.table(cohort = "CPTAC-BRCA 2020 (RNA-protein, all quantified genes)", genes = nrow(rp),
  median_rho = round(median(rp$rho_rna_protein), 3), pct_rho_pos_FDR05 = round(100 * mean(rp$rho_rna_protein > 0 & rp$padj_genomewide < FDR), 1))
cptac_cand <- v4[, .(cohort = "CPTAC-BRCA 2020 (RNA-protein, candidates)", genes = .N, median_rho = round(median(rho_rna_protein), 3),
                     pct_rho_pos_FDR05 = round(100 * mean(rho_rna_protein > 0 & padj_within_candidates < FDR), 1)), by = tier]
log_msg("CPTAC:", length(sm), "tumours with RNA + protein;", nrow(rp), "genes;", nrow(v4), "candidates quantified")

## write --------------------------------------------------------------------------------------
write_tab(v1, "validation_GSE15852_paired_expression.csv")
write_tab(v2, "validation_GSE42568_expression.csv")
if (!is.null(v3a)) { write_tab(v3a, "validation_GSE69914_cancer_vs_adjacent.csv"); write_tab(v3b, "validation_GSE69914_cancer_vs_healthy.csv")
  write_tab(v3c, "validation_GSE69914_fieldeffect_adjacent_vs_healthy.csv") }
write_tab(v4, "validation_CPTAC2020_rna_protein_candidates.csv")
summ <- rbind(summarise_validation(copy(v1), "GSE15852 RNA (paired)", "logFC", "lfc_paired"),
              summarise_validation(copy(v2), "GSE42568 RNA", "logFC", "lfc_paired"),
              if (!is.null(v3a)) summarise_validation(copy(v3a), "GSE69914 promoter methylation, cancer vs adjacent", "delta_beta", "dbeta_paired"),
              if (!is.null(v3b)) summarise_validation(copy(v3b), "GSE69914 promoter methylation, cancer vs healthy donors", "delta_beta", "dbeta_paired"),
              if (!is.null(v3c)) summarise_validation(copy(v3c), "GSE69914 field effect, normal-adjacent vs healthy donors", "delta_beta", "dbeta_paired"))
if (!is.null(v3b)) write_tab(v3b[, .(genes = .N, median_auc_tcga_direction = round(median(auc_tcga_direction), 3),
  n_auc_ge_0.80 = sum(auc_tcga_direction >= 0.8), n_auc_ge_0.90 = sum(auc_tcga_direction >= 0.9)), by = tier], "validation_GSE69914_auc_summary.csv")
write_tab(summ, "validation_direction_summary.csv"); print(summ)
write_tab(rbind(cptac_ref, cptac_cand, fill = TRUE), "validation_CPTAC2020_summary.csv"); print(rbind(cptac_ref, cptac_cand, fill = TRUE))
