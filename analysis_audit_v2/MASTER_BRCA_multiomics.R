###############################################################################
# MASTER_BRCA_multiomics.R  -  one entry point for the whole corrected project
#
# Breast cancer multi-omics (TCGA-BRCA RNA-seq + 450K methylation + RPPA),
# with patient-matched integration and independent-cohort validation.
#
# Run from the BRCA_multiomics_R_project folder:
#   Rscript analysis_audit_v2/MASTER_BRCA_multiomics.R          # all steps
#   Rscript analysis_audit_v2/MASTER_BRCA_multiomics.R 07 09 10 # selected steps
# or in RStudio: setwd("<path>/BRCA_multiomics_R_project"); source("analysis_audit_v2/MASTER_BRCA_multiomics.R")
#
# Each step runs in a fresh R process (keeps peak memory < ~12 GB on a 16 GB
# machine) and writes a log to analysis_audit_v2/logs/. Original files in
# BRCA_multiomics_results/ and GDCdata/ are read-only. GDC data already on disk
# are never re-downloaded; missing GDC files are fetched once (steps 01, 02, 08).
# Step 06a downloads extra public data (cBioPortal, GEO) once.
###############################################################################
if (!dir.exists("analysis_audit_v2"))
  stop("Set the working directory to the project folder (the one containing analysis_audit_v2/).")

steps <- c(
  "00" = "00_audit_existing_outputs",          # read-only audit of the original results
  "01" = "01_prepare_rna",                     # rebuild RNA counts from local GDC files
  "02" = "02_prepare_methylation",             # probe QC, gene-specific promoter summaries
  "03" = "03_samples_matching_covariates",     # eligibility, matching check, covariates, sample flow
  "04" = "04_rna_differential_expression",     # DESeq2 paired (primary) + full cohort (sensitivity)
  "05" = "05_methylation_differential",        # limma paired + full cohort; probe and promoter level
  "06a" = "06a_download_external",             # cBioPortal (CNA, CPTAC, METABRIC), GEO, CCLE
  "06" = "06_methylation_expression_association", # matched tumours: raw, adjusted, CNA, subtype
  "07" = "07_candidate_prioritization",        # corrected, prespecified tiers; freezes Tier 1
  "08" = "08_rppa_protein",                    # corrected RPPA analysis (same TCGA cohort)
  "09" = "09_external_validation",             # GSE15852, GSE42568, GSE69914 (+field effect, AUC), CPTAC
  "12" = "12_metabric_methylation_expression", # independent METABRIC RRBS + expression
  "13" = "13_survival",                        # exploratory prognosis: TCGA PFI -> METABRIC RFS/DSS
  "14" = "14_cell_line_model",                 # CCLE breast cell lines (model evidence)
  "15" = "15_enrichment",                      # GO enrichment of Tier 1 gene sets
  "17" = "17_ml_diagnostic",                   # ML diagnostic: nested patient-grouped CV (TCGA) + external GSE69914
  "18" = "18_ml_prognostic",                   # ML prognostic: TCGA-trained risk score, external METABRIC
  "19" = "19_demethylation_reexpression",      # 5-aza-dC re-expression in breast cancer cell lines (GSE22250, GSE71363)
  "20" = "20_celltype_deconvolution",          # EpiDISH cell-type fractions; Tier 1 robustness to composition
  "21" = "21_tnbc_subgroup",                   # prespecified TNBC subgroup with METABRIC and GSE69914 replication
  "22" = "22_validation_shortlist",            # data-driven shortlist of genes, cell lines and CpGs for wet-lab validation
  "10" = "10_integrate_evidence_and_figures",  # evidence table by source + main figures
  "11" = "11_results_numbers",                 # numbers used in the manuscript
  "16" = "16_build_supplement_and_manuscript") # Supplementary workbook/figures + manuscript .docx

## packages ----------------------------------------------------------------------
cran <- c("data.table", "ggplot2", "ggrepel", "cowplot", "jsonlite", "httr", "matrixStats", "survival", "openxlsx", "officer", "flextable", "glmnet", "ranger", "xgboost", "pROC", "nnet", "BiocManager")
bioc <- c("TCGAbiolinks", "SummarizedExperiment", "DESeq2", "limma", "BiocParallel", "minfi",
          "IlluminaHumanMethylation450kanno.ilmn12.hg19", "org.Hs.eg.db", "AnnotationDbi", "GEOquery", "GO.db", "EpiDISH", "edgeR")
miss_c <- cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_c)) install.packages(miss_c)
miss_b <- bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss_b)) BiocManager::install(miss_b, ask = FALSE, update = FALSE)

## run ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
run <- if (length(args)) steps[args] else steps
if (anyNA(run)) stop("Unknown step(s): ", paste(args[is.na(run)], collapse = ", "))
dir.create("analysis_audit_v2/logs", showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
timing <- data.frame(step = character(), seconds = numeric(), status = character())
for (s in run) {
  f <- file.path("analysis_audit_v2", "R", paste0(s, ".R"))
  lg <- file.path("analysis_audit_v2", "logs", paste0(s, ".log"))
  message(format(Sys.time(), "%H:%M:%S"), "  running ", s, "  (log: ", lg, ")")
  t0 <- Sys.time()
  st <- system2(rscript, f, stdout = lg, stderr = lg)
  dt <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  timing <- rbind(timing, data.frame(step = s, seconds = dt, status = ifelse(st == 0, "ok", "FAILED")))
  if (st != 0) { print(timing); stop("Step ", s, " failed; see ", lg) }
}
print(timing)
write.csv(timing, file.path("analysis_audit_v2", "logs", "master_run_timing.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path("analysis_audit_v2", "logs", "sessionInfo_master.txt"))
message("All requested steps finished. Key outputs: analysis_audit_v2/tables/final_evidence_table_by_source.csv, analysis_audit_v2/figures/, analysis_audit_v2/manuscript/")
