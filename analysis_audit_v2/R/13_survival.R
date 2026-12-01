###############################################################################
# 13_survival.R - EXPLORATORY prognostic association of Tier 1 candidates
# Discovery: TCGA-BRCA tumours (RNA), progression-free interval (PFI) from the
#   TCGA Pan-Cancer Clinical Data Resource (Liu et al. 2018; cBioPortal PFS_*),
#   Cox model per gene: z-scored log2 expression + age + stage (III/IV vs I/II) + PAM50
# Validation (independent): METABRIC, relapse-free survival (RFS) and
#   disease-specific survival (DSS), adjusted for age, NPI and PAM50/claudin.
# "Concordant" = same hazard direction with p<0.05 in TCGA and METABRIC.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(survival); library(DESeq2) })
t1 <- fread(file.path(TAB, "candidates_tier1_frozen.csv"))[, .(symbol, pattern)]

cox1 <- function(time, event, x, cov) {
  d <- data.frame(time, event, x = as.numeric(scale(x)), cov)
  d <- d[complete.cases(d) & d$time > 0, ]
  f <- try(coxph(Surv(time, event) ~ ., data = d), silent = TRUE)
  if (inherits(f, "try-error")) return(c(NA, NA, NA, NA, nrow(d), sum(d$event)))
  s <- summary(f)$conf.int["x", ]; p <- summary(f)$coefficients["x", "Pr(>|z|)"]
  c(s["exp(coef)"], s["lower .95"], s["upper .95"], p, nrow(d), sum(d$event))
}
## TCGA -------------------------------------------------------------------------
rna <- readRDS(file.path(RDS, "rna_all_counts.rds")); co <- readRDS(file.path(RDS, "cohorts.rds"))
st <- co$rna[group == "Tumor"]
cnt <- rna$counts[, st$barcode]; cnt <- cnt[rowSums(cnt >= 10) >= 0.1 * ncol(cnt), ]
E <- log2(sweep(cnt, 2, estimateSizeFactorsForMatrix(cnt), "/") + 1)
gn <- rna$genes$gene_name[match(rownames(E), rna$genes$gene_id)]
o <- order(gn, -rowMeans(E)); E <- E[o, ]; gn <- gn[o]; E <- E[!duplicated(gn), ]; rownames(E) <- gn[!duplicated(gn)]
tc <- fread(file.path(EXT, "cbioportal_tcga_brca_pancan_atlas_2018", "data_clinical_patient.txt"), skip = 4)
tc <- tc[match(st$patient, PATIENT_ID)]
stage <- ifelse(grepl("STAGE III|STAGE IV", tc$AJCC_PATHOLOGIC_TUMOR_STAGE, ignore.case = TRUE), "III/IV",
                ifelse(grepl("STAGE I", tc$AJCC_PATHOLOGIC_TUMOR_STAGE, ignore.case = TRUE), "I/II", NA))
covT <- data.frame(age = st$age, stage = factor(stage), pam50 = factor(st$pam50))
ev <- as.integer(sub(":.*", "", tc$PFS_STATUS)); tm <- as.numeric(tc$PFS_MONTHS)
tg <- intersect(t1$symbol, rownames(E))
rt <- rbindlist(lapply(tg, function(g) { r <- cox1(tm, ev, E[g, ], covT)
  data.table(symbol = g, TCGA_PFI_HR = r[1], TCGA_PFI_L = r[2], TCGA_PFI_U = r[3], TCGA_PFI_p = r[4], TCGA_n = r[5], TCGA_events = r[6]) }))
rt[, TCGA_PFI_FDR := p.adjust(TCGA_PFI_p, "BH")]
log_msg("TCGA PFI: genes", nrow(rt), "| n", rt$TCGA_n[1], "| events", rt$TCGA_events[1])

## METABRIC -------------------------------------------------------------------------
mb <- file.path(EXT, "cbioportal_brca_metabric")
x <- fread(file.path(mb, "data_mrna_illumina_microarray.txt")); x <- x[!is.na(Hugo_Symbol) & !duplicated(Hugo_Symbol)]
ME <- as.matrix(x[, !intersect(c("Hugo_Symbol", "Entrez_Gene_Id"), names(x)), with = FALSE]); rownames(ME) <- x$Hugo_Symbol
cp <- fread(file.path(mb, "data_clinical_patient.txt"), skip = 4)
cp <- cp[match(colnames(ME), PATIENT_ID)]
covM <- data.frame(age = cp$AGE_AT_DIAGNOSIS, npi = cp$NPI,
                   pam50 = factor(ifelse(cp$CLAUDIN_SUBTYPE %in% c("LumA", "LumB", "Her2", "Basal", "Normal", "claudin-low"), cp$CLAUDIN_SUBTYPE, NA)))
rfs_e <- as.integer(sub(":.*", "", cp$RFS_STATUS)); rfs_t <- as.numeric(cp$RFS_MONTHS)
dss_e <- as.integer(cp$VITAL_STATUS == "Died of Disease"); dss_e[cp$VITAL_STATUS == "" | is.na(cp$VITAL_STATUS)] <- NA
dss_t <- as.numeric(cp$OS_MONTHS)
mg <- intersect(tg, rownames(ME))
rm_ <- rbindlist(lapply(mg, function(g) { a <- cox1(rfs_t, rfs_e, ME[g, ], covM); b <- cox1(dss_t, dss_e, ME[g, ], covM)
  data.table(symbol = g, METABRIC_RFS_HR = a[1], METABRIC_RFS_L = a[2], METABRIC_RFS_U = a[3], METABRIC_RFS_p = a[4], METABRIC_RFS_n = a[5], METABRIC_RFS_events = a[6],
             METABRIC_DSS_HR = b[1], METABRIC_DSS_L = b[2], METABRIC_DSS_U = b[3], METABRIC_DSS_p = b[4], METABRIC_DSS_n = b[5], METABRIC_DSS_events = b[6]) }))
rm_[, `:=`(METABRIC_RFS_FDR = p.adjust(METABRIC_RFS_p, "BH"), METABRIC_DSS_FDR = p.adjust(METABRIC_DSS_p, "BH"))]
log_msg("METABRIC: genes", nrow(rm_), "| RFS n", rm_$METABRIC_RFS_n[1], "events", rm_$METABRIC_RFS_events[1], "| DSS n", rm_$METABRIC_DSS_n[1], "events", rm_$METABRIC_DSS_events[1])

s <- merge(merge(t1, rt, by = "symbol", all.x = TRUE), rm_, by = "symbol", all.x = TRUE)
s[, concordant_TCGA_METABRIC_RFS := !is.na(TCGA_PFI_p) & !is.na(METABRIC_RFS_p) & TCGA_PFI_p < FDR & METABRIC_RFS_p < FDR &
     sign(log(TCGA_PFI_HR)) == sign(log(METABRIC_RFS_HR))]
s[, concordant_TCGA_METABRIC_DSS := !is.na(TCGA_PFI_p) & !is.na(METABRIC_DSS_p) & TCGA_PFI_p < FDR & METABRIC_DSS_p < FDR &
     sign(log(TCGA_PFI_HR)) == sign(log(METABRIC_DSS_HR))]
setorder(s, TCGA_PFI_p)
write_tab(s, "survival_tier1_TCGA_METABRIC.csv")
summ <- data.table(metric = c("Tier 1 genes tested in TCGA", "TCGA tumours / PFI events", "TCGA PFI p<0.05", "TCGA PFI FDR<0.05",
  "Tier 1 genes tested in METABRIC", "METABRIC RFS n / events", "METABRIC RFS FDR<0.05", "METABRIC DSS n / events", "METABRIC DSS FDR<0.05",
  "concordant TCGA PFI & METABRIC RFS (p<0.05 both, same direction)", "concordant TCGA PFI & METABRIC DSS"),
  value = c(nrow(rt), sprintf("%d / %d", rt$TCGA_n[1], rt$TCGA_events[1]), sum(rt$TCGA_PFI_p < FDR, na.rm = TRUE), sum(rt$TCGA_PFI_FDR < FDR, na.rm = TRUE),
    nrow(rm_), sprintf("%d / %d", rm_$METABRIC_RFS_n[1], rm_$METABRIC_RFS_events[1]), sum(rm_$METABRIC_RFS_FDR < FDR, na.rm = TRUE),
    sprintf("%d / %d", rm_$METABRIC_DSS_n[1], rm_$METABRIC_DSS_events[1]), sum(rm_$METABRIC_DSS_FDR < FDR, na.rm = TRUE),
    sum(s$concordant_TCGA_METABRIC_RFS), sum(s$concordant_TCGA_METABRIC_DSS)))
write_tab(summ, "survival_summary.csv"); print(summ)
