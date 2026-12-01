###############################################################################
# 00_audit_existing_outputs.R
# Read-only audit of the ORIGINAL result tables in BRCA_multiomics_results/.
# Nothing in the original folder is modified. Findings go to
# analysis_audit_v2/tables/audit_*.csv and logs/00_audit.log.
# Run from the BRCA_multiomics_R_project folder.
###############################################################################
suppressPackageStartupMessages(library(data.table))
orig <- "BRCA_multiomics_results/tables"
out  <- "analysis_audit_v2/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
need <- file.path(orig, c("matched_sample_manifest.csv", "DESeq2_tumor_vs_normal.csv", "limma_DMP_tumor_vs_normal.csv",
                          "prioritized_candidate_genes.csv", "RPPA_long_antibody_level.csv"))
if (!all(file.exists(need))) {
  message("Original outputs are not all present (e.g. in a fresh clone); audit skipped. ",
          "The audit performed on the original files is in analysis_audit_v2/tables/audit_existing_outputs_checks.csv")
  quit(save = "no", status = 0)
}
chk <- list()
add <- function(area, check, status, detail) {
  chk[[length(chk) + 1L]] <<- data.table(area, check, status, detail)
  cat(sprintf("[%s] %s | %s | %s\n", status, area, check, detail))
}

## 1. Sample manifest ---------------------------------------------------------
man <- fread(file.path(orig, "matched_sample_manifest.csv"))
tab <- table(man$group)
add("Samples", "Matched RNA+methylation samples", "INFO",
    sprintf("%d samples: %s", nrow(man), paste(names(tab), tab, sep = "=", collapse = ", ")))
add("Samples", "Duplicate patient/sample-type keys", ifelse(anyDuplicated(man$sample) == 0, "PASS", "FAIL"),
    sprintf("%d duplicated keys", sum(duplicated(man$sample))))
pairs <- intersect(man$patient[man$group == "Tumor"], man$patient[man$group == "Normal"])
add("Samples", "Patients with both tumour and normal (paired)", "INFO",
    sprintf("%d of %d normals come from patients who also contribute a tumour; the original models treat them as independent",
            length(pairs), sum(man$group == "Normal")))

## 2. RNA DESeq2 ---------------------------------------------------------------
rna <- fread(file.path(orig, "DESeq2_tumor_vs_normal.csv"))
add("RNA", "Genes tested", "INFO", sprintf("%d genes; %d with non-NA padj", nrow(rna), sum(!is.na(rna$padj))))
add("RNA", "Genes FDR<0.05", "INFO", sprintf("%d (up %d, down %d); with |log2FC|>=1: %d",
    sum(rna$padj < 0.05, na.rm = TRUE), sum(rna$padj < 0.05 & rna$log2FoldChange > 0, na.rm = TRUE),
    sum(rna$padj < 0.05 & rna$log2FoldChange < 0, na.rm = TRUE),
    sum(rna$padj < 0.05 & abs(rna$log2FoldChange) >= 1, na.rm = TRUE)))
add("RNA", "Ensembl IDs without a symbol", "INFO", sprintf("%d of %d", sum(is.na(rna$symbol) | rna$symbol == ""), nrow(rna)))
dupsym <- rna[!is.na(symbol) & symbol != "", .N, by = symbol][N > 1]
add("RNA", "Symbols mapped from >1 Ensembl gene", ifelse(nrow(dupsym) == 0, "PASS", "WARN"),
    sprintf("%d symbols; the original candidate step keeps only the first row per symbol", nrow(dupsym)))

## 3. Methylation DMP ----------------------------------------------------------
dmp <- fread(file.path(orig, "limma_DMP_tumor_vs_normal.csv"),
             select = c("probe", "logFC", "adj.P.Val", "delta_beta", "symbol", "region"))
add("Methylation", "Probes tested", "INFO", sprintf("%d probes", nrow(dmp)))
add("Methylation", "Probes FDR<0.05", "INFO", sprintf("%d; with |delta beta|>=0.2: %d",
    sum(dmp$adj.P.Val < 0.05), sum(dmp$adj.P.Val < 0.05 & abs(dmp$delta_beta) >= 0.2)))
semi <- grepl(";", dmp$symbol)
add("Methylation", "Probe gene labels with ';' (multi-transcript annotation)", ifelse(any(semi), "FAIL", "PASS"),
    sprintf("%d of %d annotated probes carry strings like 'GENE;GENE'. The original gene-level DMP summary splits by this raw string, so these probes never match RNA symbols",
            sum(semi), sum(dmp$symbol != "" & !is.na(dmp$symbol))))
if (requireNamespace("IlluminaHumanMethylation450kanno.ilmn12.hg19", quietly = TRUE)) {
  suppressPackageStartupMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
  ann <- as.data.frame(minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))
  a <- ann[match(dmp$probe, rownames(ann)), ]
  add("Methylation", "Sex-chromosome probes retained", ifelse(any(a$chr %in% c("chrX", "chrY")), "WARN", "PASS"),
      sprintf("%d chrX/chrY probes in the tumour-normal test", sum(a$chr %in% c("chrX", "chrY"))))
  snp <- !is.na(a$Probe_rs) | !is.na(a$CpG_rs) | !is.na(a$SBE_rs)
  add("Methylation", "Probes overlapping known SNPs retained", ifelse(any(snp), "WARN", "PASS"),
      sprintf("%d probes have a SNP at the probe body, CpG or single-base extension site", sum(snp)))
}

## 4. Methylation-expression association ---------------------------------------
as <- fread(file.path(orig, "promoter_methylation_expression_association.csv"))
add("Meth-RNA", "Genes tested", "INFO", sprintf("%d genes; n per gene %d-%d", nrow(as), min(as$n), max(as$n)))
add("Meth-RNA", "Inverse associations FDR<0.05", "INFO", sprintf("%d with rho<0; %d with rho<0 and |rho|>=0.3; %d positive",
    sum(as$padj < 0.05 & as$rho < 0), sum(as$padj < 0.05 & as$rho <= -0.3), sum(as$padj < 0.05 & as$rho > 0)))
add("Meth-RNA", "Adjustment for tumour purity / subtype", "FAIL",
    "Not adjusted. Purity drives both bulk methylation and expression, so raw Spearman rho is confounded")

## 5. Candidate tiers ------------------------------------------------------------
cand <- fread(file.path(orig, "prioritized_candidate_genes.csv"))
add("Candidates", "Rows", "INFO", sprintf("%d rows", nrow(cand)))
add("Candidates", "Rows whose symbol contains ';'", ifelse(any(grepl(";", cand$symbol)), "FAIL", "PASS"),
    sprintf("%d rows are methylation-only fragments that cannot join RNA", sum(grepl(";", cand$symbol))))
tt <- cand[, .N, by = evidence_tier]
for (i in seq_len(nrow(tt))) add("Candidates", paste("Tier:", tt$evidence_tier[i]), "INFO", sprintf("%d genes", tt$N[i]))
conv <- cand[grepl("^Convergent", evidence_tier)]
add("Candidates", "Convergent tier rule (sign(rho) == -sign(log2FC))", ifelse(any(conv$rho > 0), "FAIL", "PASS"),
    sprintf("%d of %d convergent genes have POSITIVE methylation-expression rho (all are down-regulated genes). Promoter silencing predicts rho<0 regardless of fold-change direction",
            sum(conv$rho > 0, na.rm = TRUE), nrow(conv)))
add("Candidates", "Direction concordance used in tiers", "FAIL",
    sprintf("Tiers ignore direction_concordant; %d of %d 'RNA + promoter methylation' genes are direction-discordant. delta_beta_median also pools gene-body probes",
            sum(cand$evidence_tier != "Exploratory" & cand$direction_concordant %in% FALSE),
            sum(cand$evidence_tier != "Exploratory")))

## 6. RPPA -----------------------------------------------------------------------
rp <- fread(file.path(orig, "RPPA_tumor_vs_normal.csv"))
rl <- fread(file.path(orig, "RPPA_long_antibody_level.csv"))
smp <- unique(rl[, .(sample, patient, group)])
add("RPPA", "Samples / antibodies", "INFO", sprintf("%d samples (%s); %d targets tested",
    nrow(smp), paste(names(table(smp$group)), table(smp$group), sep = "=", collapse = ", "), nrow(rp)))
dupp <- smp[, .N, by = .(patient, group)][N > 1]
add("RPPA", "Several samples per patient and group", ifelse(nrow(dupp) == 0, "PASS", "FAIL"),
    sprintf("%d patient/group combinations contribute >1 sample (pseudo-replication)", nrow(dupp)))
add("RPPA", "Target names are antibody labels, not gene symbols", "WARN",
    sprintf("examples: %s", paste(head(rp$gene, 8), collapse = ", ")))
add("RPPA", "Targets matching an RNA symbol directly", "INFO",
    sprintf("%d of %d", sum(rp$gene %in% rna$symbol), nrow(rp)))
add("RPPA", "Phospho-specific antibodies mixed with total protein", ifelse(any(grepl("_p[STY]", rp$gene)), "WARN", "PASS"),
    sprintf("%d phospho targets", sum(grepl("_p[STY]", rp$gene))))

## 7. Ribo-seq -------------------------------------------------------------------
rc <- fread("data/riboseq_gene_counts.tsv")
ids <- as.integer(sub("ENSG0+", "", rc$gene_id))
add("Ribo-seq", "Input gene IDs", "FAIL",
    sprintf("%d genes with consecutive IDs %s..%s, generic 'Control/Case' labels, 2 replicates per arm, no accession. This is placeholder/simulated data, not breast-cancer Ribo-seq",
            nrow(rc), rc$gene_id[1], rc$gene_id[nrow(rc)]))
add("Ribo-seq", "IDs strictly consecutive", ifelse(all(diff(ids) == 1), "FAIL", "INFO"),
    "consecutive Ensembl numbering does not occur in a real gene-level count matrix")

## 8. Final integrated table -----------------------------------------------------
fin <- fread(file.path(orig, "final_integrated_candidate_evidence.csv"))
add("Integration", "Ribo columns joined into patient evidence", ifelse("Ribo_interaction_padj" %in% names(fin), "FAIL", "PASS"),
    sprintf("%d genes received Ribo values from the placeholder data", sum(!is.na(fin$Ribo_interaction_padj))))
add("Integration", "evidence_count distribution", "INFO",
    paste(names(table(fin$evidence_count)), table(fin$evidence_count), sep = "=", collapse = ", "))
add("Integration", "Covariates in any model", "FAIL", "No age, subtype, purity, batch or pairing in RNA, methylation or RPPA models")

res <- rbindlist(chk)
fwrite(res, file.path(out, "audit_existing_outputs_checks.csv"))
cat("\nWrote", file.path(out, "audit_existing_outputs_checks.csv"), "\n")
