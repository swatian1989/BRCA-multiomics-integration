###############################################################################
# 18_ml_prognostic.R  (exploratory; reported following TRIPOD+AI principles)
# Tier 1 expression -> elastic-net Cox and random survival forest trained on
# TCGA progression-free interval; internal 5-fold CV C-index in TCGA; external
# test in METABRIC (RFS, DSS): C-index, HR per SD adjusted for age, NPI and
# PAM50/claudin subtype, likelihood-ratio test of added value, KM median split.
# Expression is z-scored per gene within each cohort (no outcome information).
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(glmnet); library(ranger); library(survival); library(DESeq2) })
t1 <- fread(file.path(TAB, "candidates_tier1_frozen.csv"))
## ---------------------------------------------------------------- B. prognostic
rna <- readRDS(file.path(RDS, "rna_all_counts.rds")); co <- readRDS(file.path(RDS, "cohorts.rds"))
st <- co$rna[group == "Tumor"]
cnt <- rna$counts[, st$barcode]; cnt <- cnt[rowSums(cnt >= 10) >= 0.1 * ncol(cnt), ]
E <- log2(sweep(cnt, 2, estimateSizeFactorsForMatrix(cnt), "/") + 1)
gn <- rna$genes$gene_name[match(rownames(E), rna$genes$gene_id)]
o <- order(gn, -rowMeans(E)); E <- E[o, ]; gn <- gn[o]; E <- E[!duplicated(gn), ]; rownames(E) <- gn[!duplicated(gn)]
tc <- fread(file.path(EXT, "cbioportal_tcga_brca_pancan_atlas_2018", "data_clinical_patient.txt"), skip = 4)[match(st$patient, PATIENT_ID)]
mb <- file.path(EXT, "cbioportal_brca_metabric")
x <- fread(file.path(mb, "data_mrna_illumina_microarray.txt")); x <- x[!is.na(Hugo_Symbol) & !duplicated(Hugo_Symbol)]
ME <- as.matrix(x[, !intersect(c("Hugo_Symbol", "Entrez_Gene_Id"), names(x)), with = FALSE]); rownames(ME) <- x$Hugo_Symbol; rm(x)
cp <- fread(file.path(mb, "data_clinical_patient.txt"), skip = 4)[match(colnames(ME), PATIENT_ID)]
g <- intersect(intersect(t1$symbol, rownames(E)), rownames(ME))
zrow <- function(M) { Z <- t(apply(M, 1, function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE))); Z[!is.finite(Z)] <- 0; Z }  # per-gene z within cohort (unsupervised)
XT <- t(zrow(E[g, ])); XM <- t(zrow(ME[g, ]))
okT <- !is.na(tc$PFS_MONTHS) & as.numeric(tc$PFS_MONTHS) > 0
yT <- Surv(as.numeric(tc$PFS_MONTHS)[okT], as.integer(sub(":.*", "", tc$PFS_STATUS))[okT]); XT <- XT[okT, ]
set.seed(7); ec <- cv.glmnet(XT, yT, family = "cox", alpha = 0.5, nfolds = 10)
rsf <- ranger(x = as.data.frame(XT), y = yT, num.trees = 1000, min.node.size = 15, seed = 7, importance = "permutation")
score <- function(X) list(`Elastic-net Cox` = as.numeric(predict(ec, X, s = "lambda.min", type = "link")),
                          `Random survival forest` = rowSums(predict(rsf, as.data.frame(X))$chf))
## internal CV C-index (TCGA)
set.seed(11); fo <- sample(rep(1:5, length.out = nrow(XT))); cvc <- list()
for (k in 1:5) {
  e2 <- cv.glmnet(XT[fo != k, ], yT[fo != k], family = "cox", alpha = 0.5, nfolds = 5)
  r2 <- ranger(x = as.data.frame(XT[fo != k, ]), y = yT[fo != k], num.trees = 500, min.node.size = 15, seed = 7)
  s1 <- as.numeric(predict(e2, XT[fo == k, ], s = "lambda.min", type = "link")); s2 <- rowSums(predict(r2, as.data.frame(XT[fo == k, ]))$chf)
  cvc[[k]] <- data.table(fold = k, `Elastic-net Cox` = concordance(yT[fo == k] ~ s1, reverse = TRUE)$concordance,
                         `Random survival forest` = concordance(yT[fo == k] ~ s2, reverse = TRUE)$concordance)
}
cvc <- rbindlist(cvc)
## external METABRIC
endp <- list(RFS = list(t = as.numeric(cp$RFS_MONTHS), e = as.integer(sub(":.*", "", cp$RFS_STATUS))),
             DSS = list(t = as.numeric(cp$OS_MONTHS), e = ifelse(cp$VITAL_STATUS == "Died of Disease", 1L, ifelse(cp$VITAL_STATUS %in% c("Living", "Died of Other Causes"), 0L, NA_integer_))))
clin <- data.frame(age = cp$AGE_AT_DIAGNOSIS, npi = cp$NPI,
                   pam50 = factor(ifelse(cp$CLAUDIN_SUBTYPE %in% c("LumA", "LumB", "Her2", "Basal", "Normal", "claudin-low"), cp$CLAUDIN_SUBTYPE, NA)))
sc <- score(XM); prog <- list(); km <- list()
for (ep in names(endp)) for (mod in names(sc)) {
  d <- data.frame(time = endp[[ep]]$t, event = endp[[ep]]$e, risk = as.numeric(scale(sc[[mod]])), clin)
  d <- d[complete.cases(d) & d$time > 0, ]
  c_risk <- concordance(Surv(time, event) ~ risk, data = d, reverse = TRUE)
  f0 <- coxph(Surv(time, event) ~ age + npi + pam50, data = d); f1 <- coxph(Surv(time, event) ~ risk + age + npi + pam50, data = d)
  hr <- summary(f1)$conf.int["risk", ]; lrt <- anova(f0, f1)
  d$grp <- factor(ifelse(d$risk > median(d$risk), "High", "Low"), levels = c("Low", "High"))
  lr <- survdiff(Surv(time, event) ~ grp, data = d)
  prog[[length(prog) + 1]] <- data.table(endpoint = ep, model = mod, n = nrow(d), events = sum(d$event),
    c_index_score = c_risk$concordance, c_index_se = sqrt(c_risk$var),
    c_index_clinical = concordance(f0)$concordance, c_index_clinical_plus_score = concordance(f1)$concordance,
    adj_HR_per_SD = hr["exp(coef)"], HR_low = hr["lower .95"], HR_high = hr["upper .95"],
    adj_HR_p = summary(f1)$coefficients["risk", "Pr(>|z|)"], LRT_added_value_p = lrt[2, "Pr(>|Chi|)"],
    logrank_p_median_split = pchisq(lr$chisq, 1, lower.tail = FALSE))
  sf <- survfit(Surv(time, event) ~ grp, data = d)
  km[[length(km) + 1]] <- data.table(endpoint = ep, model = mod, time = sf$time, surv = sf$surv,
                                     strata = rep(sub("grp=", "", names(sf$strata)), sf$strata))
}
prog <- rbindlist(prog)
write_tab(prog, "ml_prognostic_external_METABRIC.csv"); print(prog)
write_tab(data.table(model = c("Elastic-net Cox", "Random survival forest"), tcga_cv_c_index_mean = colMeans(cvc[, -1]),
                     tcga_cv_c_index_sd = apply(cvc[, -1], 2, sd), genes = length(g), tcga_n = nrow(XT), tcga_events = sum(yT[, 2])), "ml_prognostic_internal_TCGA_cv.csv")
fwrite(rbindlist(km), file.path(TAB, "ml_prognostic_km_points.csv"))
cf <- as.matrix(coef(ec, s = "lambda.min")); write_tab(data.table(gene = rownames(cf), enet_cox_coef = cf[, 1])[enet_cox_coef != 0][order(-abs(enet_cox_coef))], "ml_prognostic_enet_cox_coefficients.csv")
writeLines(capture.output(sessionInfo()), file.path(LOG, "sessionInfo_18.txt"))
