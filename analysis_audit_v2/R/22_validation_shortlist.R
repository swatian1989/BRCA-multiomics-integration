###############################################################################
# 22_validation_shortlist.R - data-driven shortlist for WET-LAB validation
# Selects hypermethylated/down-regulated genes (best suited to methylation-
# silencing experiments) from:
#   A. overall Tier 1: CNA-robust, robust to EpiDISH composition, replicated in
#      >= 3 independent sources
#   B. TNBC-specific Tier 1: not in overall Tier 1, association stronger in TNBC
#      (heterogeneity FDR < 0.05), robust to composition
# For each gene it reports PubMed record counts (breast methylation; TNBC/basal),
# CCLE breast cell-line promoter methylation and expression (to choose positive
# and negative control lines) and the 450K promoter CpGs with the largest paired
# tumour-normal delta beta (targets for pyrosequencing / MSP primer design).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })

ev <- fread(file.path(TAB, "final_evidence_table_by_source.csv"))
dc <- fread(file.path(TAB, "deconvolution_tier1_robustness.csv"))
tn <- fread(file.path(TAB, "tnbc_tier1_genes.csv"))
A <- merge(ev[tier == "Tier 1: convergent" & pattern == "hypermethylated / down"], dc[, .(symbol, rho_a1, padj_a1)], by = "symbol")
A <- A[TCGA_CNA_robust == TRUE & rho_a1 < 0 & padj_a1 < FDR & n_independent_replications >= 3]
A <- A[order(-n_independent_replications, TCGA_rho_adj)][, .(symbol, set = "Overall Tier 1", lfc = TCGA_rna_log2FC_paired, dbeta = TCGA_promoter_dbeta_paired,
        rho = TCGA_rho_adj, replications = paste0(n_independent_replications, "/", n_independent_tested))]
B <- tn[in_overall_tier1 == FALSE & pattern == "hypermethylated / down" & het_padj < FDR & abs(rho_tnbc) > abs(rho_nontnbc) & retained_comp == TRUE]
B <- B[order(rho_tnbc)][, .(symbol, set = "TNBC-specific Tier 1", lfc, dbeta, rho = rho_tnbc, replications = "TNBC subgroup")]
cand <- rbind(A, B)

## PubMed record counts (NCBI E-utilities) ---------------------------------------------------
cnt <- function(q) { u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=0&term=", URLencode(q, reserved = TRUE))
  for (k in 1:3) { r <- tryCatch(as.integer(fromJSON(u)$esearchresult$count), error = function(e) NA); if (!is.na(r)) return(r); Sys.sleep(2) }; NA_integer_ }
cand[, pubmed_breast_methylation := sapply(symbol, function(g) { Sys.sleep(0.4); cnt(sprintf("%s[tiab] AND breast[tiab] AND methylat*[tiab]", g)) })]
cand[, pubmed_tnbc_basal := sapply(symbol, function(g) { Sys.sleep(0.4); cnt(sprintf('%s[tiab] AND ("triple negative"[tiab] OR "triple-negative"[tiab] OR basal-like[tiab] OR TNBC[tiab])', g)) })]

## CCLE breast cell lines: promoter methylation and expression ----------------------------------
cc <- file.path(EXT, "ccle_legacy")
r <- fread(file.path(cc, "CCLE_RRBS_TSS1kb_20181022.txt.gz"))
lines_r <- grep("_BREAST$", names(r), value = TRUE)
gene <- sub("_.*$", "", r[[1]])
R <- as.matrix(r[, ..lines_r]); suppressWarnings(storage.mode(R) <- "double")
R <- rowsum(R, gene, na.rm = TRUE) / rowsum((!is.na(R)) * 1, gene)
e <- fread(file.path(cc, "CCLE_RNAseq_genes_rpkm_20180929.gct.gz"), skip = 2)
lines_e <- grep("_BREAST$", names(e), value = TRUE)
X <- log2(as.matrix(e[, ..lines_e]) + 1); o <- order(e$Description, -rowMeans(X)); X <- X[o, ]; d <- e$Description[o]
X <- X[!duplicated(d), ]; rownames(X) <- d[!duplicated(d)]
show <- c("MCF7", "T47D", "ZR751", "SKBR3", "MDAMB231", "MDAMB468", "BT549", "HS578T", "HCC1937", "HCC38", "HCC1806", "BT20", "HCC70", "MDAMB453")
cl <- rbindlist(lapply(cand$symbol, function(g) rbindlist(lapply(show, function(L) {
  ln <- paste0(L, "_BREAST")
  data.table(symbol = g, cell_line = L,
             promoter_beta = if (g %in% rownames(R) && ln %in% colnames(R)) round(R[g, ln], 2) else NA_real_,
             log2_rpkm = if (g %in% rownames(X) && ln %in% colnames(X)) round(X[g, ln], 2) else NA_real_) }))))
cl[, status := fifelse(promoter_beta >= 0.5, "methylated", fifelse(promoter_beta < 0.2, "unmethylated", "intermediate"))]
cs <- cl[!is.na(promoter_beta), .(methylated_lines = paste(cell_line[status == "methylated"], collapse = ", "),
                                   unmethylated_lines = paste(cell_line[status == "unmethylated"], collapse = ", ")), by = symbol]
cand <- merge(cand, cs, by = "symbol", all.x = TRUE)

## CpG targets for assay design (450K promoter probes, largest paired delta beta) ----------------
pr <- fread(file.path(TAB, "methylation_probe_DMP_paired_and_full.csv.gz"),
            select = c("probe", "delta_beta_paired", "padj_paired", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island", "chr", "pos"))
cpg <- rbindlist(lapply(cand$symbol, function(g) {
  hit <- pr[grepl(paste0("(^|;)", g, "(;|$)"), UCSC_RefGene_Name) & grepl(PROMOTER_RE, UCSC_RefGene_Group) & padj_paired < FDR]
  hit[order(-abs(delta_beta_paired))][1:min(.N, 4)][, .(symbol = g, probe, chr, pos_hg19 = pos, island = Relation_to_Island,
                                                       delta_beta_paired = round(delta_beta_paired, 3), padj_paired = signif(padj_paired, 2))]
}))
cpg <- cpg[!is.na(probe)]
cand[, n_target_cpgs := cpg[, .N, by = symbol]$N[match(symbol, cpg[, .N, by = symbol]$symbol)]]
cand[, `:=`(lfc = round(lfc, 2), dbeta = round(dbeta, 3), rho = round(rho, 2))]
setorder(cand, set, pubmed_breast_methylation, rho)
write_tab(cand, "validation_shortlist_genes.csv")
write_tab(cl, "validation_cell_line_status.csv")
write_tab(cpg, "validation_cpg_targets.csv")
print(cand[, .(symbol, set, lfc, dbeta, rho, replications, pubmed_breast_methylation, pubmed_tnbc_basal, methylated_lines, unmethylated_lines)])

## Priority panel for a first validation round ------------------------------------------------------
## Overall: replicated in >= 4 independent sources, <= 2 breast-methylation PubMed records, at least one
## methylated and one unmethylated CCLE breast line. TNBC-specific: <= 2 TNBC/basal records, methylated in
## >= 1 TNBC line and unmethylated in >= 1 line. Plus an established positive-control gene (CDO1).
tnbc_lines <- c("MDAMB231", "MDAMB468", "BT549", "HS578T", "HCC1937", "HCC38", "HCC1806", "BT20", "HCC70")
has <- function(x, set) sapply(strsplit(ifelse(is.na(x), "", x), ", "), function(v) any(v %in% set))
nz <- function(x) nzchar(ifelse(is.na(x), "", x))
cand[, n_rep := suppressWarnings(as.integer(sub("/.*", "", replications)))]
pA <- cand[set == "Overall Tier 1" & n_rep >= 4 & pubmed_breast_methylation <= 2 & nz(methylated_lines) & nz(unmethylated_lines) & n_target_cpgs >= 1][order(rho)]
pB <- cand[set == "TNBC-specific Tier 1" & pubmed_tnbc_basal <= 2 & has(methylated_lines, tnbc_lines) & nz(unmethylated_lines) & n_target_cpgs >= 1][order(rho)]
pri <- rbind(pA[1:min(.N, 4)][, role := "Primary candidate (overall Tier 1)"], pA[5:min(.N, 6)][, role := "Alternate (overall Tier 1)"],
             pB[1:min(.N, 2)][, role := "Primary candidate (TNBC-specific)"], pB[3:min(.N, 3)][, role := "Alternate (TNBC-specific)"],
             cand[symbol == "CDO1"][, role := "Positive control (established breast methylation gene)"], fill = TRUE)
pri <- pri[!is.na(symbol)][, .(role, symbol, set, lfc, dbeta, rho, replications, pubmed_breast_methylation, pubmed_tnbc_basal, methylated_lines, unmethylated_lines, n_target_cpgs)]
write_tab(pri, "validation_priority_panel.csv"); print(pri[, .(role, symbol, rho, pubmed_breast_methylation, methylated_lines, unmethylated_lines)])
