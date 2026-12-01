###############################################################################
# 03_samples_matching_covariates.R
# * eligibility for RNA (female, not FFPE, one aliquot per patient/sample type)
# * verifies that the rebuilt RNA counts and QC'd betas are IDENTICAL to the
#   original matched_inputs.rds for the same patient/sample-type keys
# * builds the patient-matched tumour set, covariates and the sample-flow table
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(TCGAbiolinks); library(jsonlite); library(httr) })

rna <- readRDS(file.path(RDS, "rna_all_counts.rds"))
me  <- readRDS(file.path(RDS, "methylation_qc.rds"))

## Sample-level preservation and patient-level sex/age from the GDC API -------
body <- list(filters = list(op = "=", content = list(field = "project.project_id", value = "TCGA-BRCA")),
  fields = "submitter_id,demographic.gender,demographic.sex_at_birth,demographic.age_at_index,samples.submitter_id,samples.preservation_method",
  format = "JSON", size = "3000")
r <- POST("https://api.gdc.cancer.gov/cases", body = body, encode = "json")
stop_for_status(r)
hits <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)$data$hits
cases <- rbindlist(lapply(hits, function(h) data.table(patient = h$submitter_id,
  sex = if (!is.null(h$demographic$sex_at_birth)) h$demographic$sex_at_birth else
        if (!is.null(h$demographic$gender)) h$demographic$gender else NA_character_,
  age = if (is.null(h$demographic$age_at_index)) NA_real_ else as.numeric(h$demographic$age_at_index))))
samp <- rbindlist(lapply(hits, function(h) rbindlist(lapply(h$samples, function(s)
  data.table(sample = s$submitter_id, preservation = if (is.null(s$preservation_method)) NA_character_ else s$preservation_method)))))
log_msg("GDC cases:", nrow(cases), "| samples:", nrow(samp))

rs <- copy(rna$samples)
rs[, sample := substr(barcode, 1, 16)]
rs <- merge(rs, cases, by = "patient", all.x = TRUE)
rs[, preservation := samp$preservation[match(sample, samp$sample)]]
flow <- list(list("RNA-seq: GDC STAR-count files (primary tumour + solid normal)", nrow(rs)))
rs[, eligible := !is.na(group) & sex %in% "female" & !(preservation %in% "FFPE")]
flow[[2]] <- list("RNA-seq: after excluding male/unknown sex and FFPE", sum(rs$eligible))
po <- pick_one(rs$barcode[rs$eligible])
rs[, selected := barcode %in% po$barcode[po$keep]]
flow[[3]] <- list("RNA-seq: one aliquot per patient and sample type", sum(rs$selected))

## PAM50 and purity ------------------------------------------------------------
sub <- as.data.table(TCGAquery_subtype("BRCA"))
pam <- setNames(as.character(sub$BRCA_Subtype_PAM50), sub$patient)
data(Tumor.purity, package = "TCGAbiolinks")
tp <- as.data.table(Tumor.purity)[Cancer.type == "BRCA"]
tp[, CPE := as.numeric(sub(",", ".", CPE))]
rs[, pam50 := pam[patient]]
rs[, purity_CPE := ifelse(group == "Tumor", tp$CPE[match(sample, tp$Sample.ID)], NA_real_)]
rna_sel <- rs[selected == TRUE][order(group, patient)]
write_tab(rs, "rna_all_samples_annotated.csv")

## Verify against the original matched_inputs.rds ------------------------------
orig <- readRDS(file.path(ORIG_RDS, "matched_inputs.rds"))
okeys <- colnames(orig$counts)
set.seed(1); pr <- sample(intersect(rownames(orig$betas), rownames(me$betas)), 20000)
obeta <- orig$betas[pr, ]; ocount <- orig$counts
rm(orig); invisible(gc())
key_rna <- paste(rna_sel$patient, rna_sel$group, sep = "_")
m <- match(okeys, key_rna)
same_counts <- vapply(seq_along(okeys), function(j) !is.na(m[j]) &&
  identical(as.integer(ocount[, j]), as.integer(rna$counts[rownames(ocount), rna_sel$barcode[m[j]]])), logical(1))
ms <- me$samples
key_me <- paste(ms$patient, ms$group, sep = "_")
mm <- match(okeys, key_me)
raw_ok <- !is.na(obeta)
same_beta <- vapply(seq_along(okeys), function(j) {
  if (is.na(mm[j])) return(NA)
  b <- me$betas[pr, mm[j]]; o <- obeta[, j]; k <- raw_ok[, j]
  isTRUE(all.equal(unname(b[k]), unname(o[k]), tolerance = 1e-12))
}, logical(1))
ver <- data.table(original_key = okeys,
  in_corrected_rna = !is.na(m), rna_counts_identical = same_counts,
  in_corrected_methylation = !is.na(mm), betas_identical_on_20000_probes = same_beta)
write_tab(ver, "verification_original_vs_rebuilt.csv")
log_msg("original keys:", length(okeys), "| RNA identical:", sum(same_counts),
        "| absent from corrected RNA (male/FFPE):", sum(is.na(m)),
        "| betas identical:", sum(same_beta, na.rm = TRUE), "| absent from corrected methylation:", sum(is.na(mm)))
rm(ocount, obeta); invisible(gc())

## Cohorts ---------------------------------------------------------------------
pairs_rna <- intersect(rna_sel[group == "Tumor", patient], rna_sel[group == "Normal", patient])
pairs_me  <- intersect(ms[group == "Tumor", patient], ms[group == "Normal", patient])
matched_t <- intersect(rna_sel[group == "Tumor", patient], ms[group == "Tumor", patient])
matched_n <- intersect(rna_sel[group == "Normal", patient], ms[group == "Normal", patient])
cov_ok <- rna_sel[group == "Tumor" & patient %in% matched_t & !is.na(purity_CPE) &
                  pam50 %in% c("LumA", "LumB", "Her2", "Basal", "Normal") & !is.na(age), patient]
cohorts <- list(rna = rna_sel, pairs_rna = pairs_rna, pairs_me = pairs_me,
                matched_tumours = matched_t, matched_normals = matched_n, matched_tumours_cov = cov_ok)
saveRDS(cohorts, file.path(RDS, "cohorts.rds"))

mflow <- fread(file.path(TAB, "methylation_sample_flow.csv"))
fl <- rbind(rbindlist(lapply(flow, function(z) data.table(step = z[[1]], n = as.integer(z[[2]])))), mflow,
  data.table(step = c("RNA-seq selected: tumours", "RNA-seq selected: normals", "RNA-seq: patients with tumour + normal (paired)",
                      "Methylation selected: tumours", "Methylation selected: normals", "Methylation: patients with tumour + normal (paired)",
                      "Patient-matched RNA + methylation: tumours", "Patient-matched RNA + methylation: normals",
                      "Matched tumours with purity (CPE), PAM50 and age"),
             n = c(sum(rna_sel$group == "Tumor"), sum(rna_sel$group == "Normal"), length(pairs_rna),
                   sum(ms$group == "Tumor"), sum(ms$group == "Normal"), length(pairs_me),
                   length(matched_t), length(matched_n), length(cov_ok))))
write_tab(fl, "sample_flow.csv")
print(fl)

## Table 1: characteristics of the matched tumour cohort -----------------------
t1 <- rna_sel[group == "Tumor" & patient %in% matched_t]
t1[, stage_m := ms$stage[match(patient, ms$patient)]]
tab1 <- rbind(
  data.table(variable = "Patients (n)", level = "", value = as.character(nrow(t1))),
  data.table(variable = "Age, years", level = "median (IQR)",
             value = sprintf("%.0f (%.0f-%.0f)", median(t1$age, na.rm = TRUE), quantile(t1$age, .25, na.rm = TRUE), quantile(t1$age, .75, na.rm = TRUE))),
  t1[, .(variable = "PAM50", value = sprintf("%d (%.1f%%)", .N, 100 * .N / nrow(t1))), by = .(level = fifelse(is.na(pam50), "missing", pam50))][, .(variable, level, value)],
  t1[, .(variable = "AJCC stage", value = sprintf("%d (%.1f%%)", .N, 100 * .N / nrow(t1))),
     by = .(level = fifelse(is.na(stage_m), "missing", sub("^Stage ([IV]+).*", "Stage \\1", stage_m)))][order(level), .(variable, level, value)],
  data.table(variable = "Tumour purity (CPE)", level = "median (IQR)",
             value = sprintf("%.2f (%.2f-%.2f); missing %d", median(t1$purity_CPE, na.rm = TRUE),
                             quantile(t1$purity_CPE, .25, na.rm = TRUE), quantile(t1$purity_CPE, .75, na.rm = TRUE), sum(is.na(t1$purity_CPE)))))
write_tab(tab1, "table1_matched_tumour_characteristics.csv")
