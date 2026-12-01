###############################################################################
# 02_prepare_methylation.R
# Probe QC and gene-level promoter summaries from the cached GDC 450K object
# (BRCA_multiomics_results/rds/brca_methylation.rds, read-only).
# Fixes versus the original script:
#  * removes chrX/chrY probes and probes with a SNP at the CpG or single-base-
#    extension site (hg19 manifest), in addition to GDC/SeSAMe masking (NA);
#  * imputes the few remaining NAs within group (tumour or normal), not across
#    groups;
#  * assigns a probe to a gene's promoter only when THAT gene's paired
#    UCSC_RefGene_Group entry is TSS1500/TSS200/5'UTR/1stExon (the original
#    assigned multi-gene probes to every listed gene).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({
  library(SummarizedExperiment); library(data.table); library(TCGAbiolinks)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})

src <- file.path(ORIG_RDS, "brca_methylation.rds")          # cached by the original project (read-only)
if (!file.exists(src)) src <- file.path(RDS, "brca_methylation_gdc.rds")
if (!file.exists(src)) {                                       # self-contained fallback: download what is missing, prepare once
  q <- GDCquery(project = "TCGA-BRCA", data.category = "DNA Methylation", data.type = "Methylation Beta Value",
                platform = "Illumina Human Methylation 450", sample.type = c("Primary Tumor", "Solid Tissue Normal"))
  GDCdownload(q, method = "api", files.per.chunk = 20, directory = file.path(PROJ, "GDCdata"))
  saveRDS(GDCprepare(q, directory = file.path(PROJ, "GDCdata")), src)
}
se <- readRDS(src)
cd <- as.data.frame(colData(se))
log_msg("methylation object:", nrow(se), "probes x", ncol(se), "samples")

## Samples: primary tumour / solid normal, female, not FFPE, one per patient-group
smp <- data.table(barcode = colnames(se), patient = patient_id(colnames(se)),
                  group = group_of(colnames(se)), sex = cd$sex_at_birth,
                  preservation = cd$preservation_method, plate = plate_id(colnames(se)))
flow <- list(c("Methylation: GDC 450K samples (primary tumour + solid normal)", nrow(smp)))
smp[, eligible := !is.na(group) & sex %in% "female" & !(preservation %in% "FFPE")]
flow[[2]] <- c("Methylation: after excluding male/unknown sex and FFPE", sum(smp$eligible))
po <- pick_one(smp$barcode[smp$eligible])
keep_bc <- po$barcode[po$keep]
flow[[3]] <- c("Methylation: one aliquot per patient and sample type", length(keep_bc))
smp[, selected := barcode %in% keep_bc]

betas <- as.matrix(assay(se)[, keep_bc])
clin <- cd[keep_bc, ]
rm(se); invisible(gc())

## Probe QC ---------------------------------------------------------------------
ann <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))
qc <- data.table(probe = rownames(betas))
qc[, in_manifest := probe %in% rownames(ann)]
a <- ann[match(qc$probe, rownames(ann)), ]
qc[, sex_chr := a$chr %in% c("chrX", "chrY")]
qc[, snp := !is.na(a$CpG_rs) | !is.na(a$SBE_rs)]
qc[, na_frac := rowMeans(is.na(betas))]
qc[, pass := in_manifest & !sex_chr & !snp & na_frac <= 0.05]
probe_flow <- data.table(step = c("450K probes in GDC object", "in hg19 manifest", "not on chrX/chrY",
                                  "no SNP at CpG/SBE", "<=5% missing (GDC SeSAMe masking)"),
  n = c(nrow(qc), sum(qc$in_manifest), sum(qc$in_manifest & !qc$sex_chr),
        sum(qc$in_manifest & !qc$sex_chr & !qc$snp), sum(qc$pass)))
betas <- betas[qc$pass, ]
grp <- group_of(colnames(betas))
for (g in c("Tumor", "Normal")) {
  idx <- which(grp == g); sub <- betas[, idx]
  na <- which(is.na(sub), arr.ind = TRUE)
  if (nrow(na)) { med <- matrixStats::rowMedians(sub, na.rm = TRUE); sub[na] <- med[na[, 1]]; betas[, idx] <- sub }
}
stopifnot(!anyNA(betas))
log_msg("probes kept:", nrow(betas))

## Gene-specific promoter assignment -------------------------------------------
aa <- ann[rownames(betas), c("UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island", "chr", "pos")]
nm <- strsplit(aa$UCSC_RefGene_Name, ";", fixed = TRUE)
gp <- strsplit(aa$UCSC_RefGene_Group, ";", fixed = TRUE)
pg <- rbindlist(lapply(seq_along(nm), function(i) {
  if (!length(nm[[i]])) return(NULL)
  data.table(probe = rownames(aa)[i], gene = nm[[i]], region = gp[[i]])
}))
pg <- unique(pg[grepl(PROMOTER_RE, region), .(probe, gene)])
log_msg("promoter probe-gene pairs:", nrow(pg), "| genes:", uniqueN(pg$gene))
idx <- split(match(pg$probe, rownames(betas)), pg$gene)
prom <- t(vapply(idx, function(i) colMeans(betas[i, , drop = FALSE]), numeric(ncol(betas))))
n_probe <- lengths(idx)

## Clinical covariates ----------------------------------------------------------
data(Tumor.purity, package = "TCGAbiolinks")
tp <- as.data.table(Tumor.purity)[Cancer.type == "BRCA"]
tp[, CPE := as.numeric(sub(",", ".", CPE))]
samples <- data.table(barcode = colnames(betas), patient = patient_id(colnames(betas)),
  group = grp, plate = plate_id(colnames(betas)), tss = tss_id(colnames(betas)),
  age = as.numeric(clin$age_at_index), pam50 = clin$paper_BRCA_Subtype_PAM50,
  stage = clin$ajcc_pathologic_stage, vital_status = clin$vital_status,
  days_to_death = as.numeric(clin$days_to_death), days_to_last_follow_up = as.numeric(clin$days_to_last_follow_up))
samples[, purity_CPE := tp$CPE[match(substr(barcode, 1, 16), tp$Sample.ID)]]
samples[group == "Normal", purity_CPE := NA_real_]

saveRDS(list(betas = betas, samples = samples, probe_annot = aa,
             promoter = prom, promoter_n_probes = n_probe, promoter_pairs = pg),
        file.path(RDS, "methylation_qc.rds"))
write_tab(probe_flow, "methylation_probe_flow.csv")
write_tab(smp, "methylation_all_samples.csv")
write_tab(as.data.table(do.call(rbind, flow))[, .(step = V1, n = as.integer(V2))], "methylation_sample_flow.csv")
log_msg("done:", nrow(betas), "probes;", nrow(prom), "promoter genes;", ncol(betas), "samples")
