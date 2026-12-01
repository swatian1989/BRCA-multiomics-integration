###############################################################################
# 17_ml_diagnostic.R  (reported following TRIPOD+AI principles)
# A. DIAGNOSTIC: tumour vs normal from gene-level promoter methylation.
#    Training/internal validation: TCGA (nested, patient-grouped, stratified
#    5-fold CV x 3 repeats). Feature selection (limma, top 100 promoters with
#    |dbeta|>=0.10) is re-done INSIDE every training fold -> no leakage.
#    A knowledge-driven feature set (frozen Tier 1 genes) is also evaluated;
#    its internal CV is optimistic because Tier 1 was defined on all TCGA data.
#    Models: elastic-net logistic regression, random forest, gradient boosting
#    (xgboost) and a single-hidden-layer feed-forward neural network (nnet).
#    External test: GSE69914 (independent 450K cohort), cancer vs healthy-donor
#    breast and cancer vs normal-adjacent tissue. No GEO data used for training.
# (Prognostic models: see 18_ml_prognostic.R)
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(data.table); library(limma); library(glmnet); library(ranger)
  library(xgboost); library(nnet); library(pROC); library(survival); library(DESeq2) })
toM <- function(b) { b <- pmin(pmax(b, 1e-3), 1 - 1e-3); log2(b / (1 - b)) }
t1 <- fread(file.path(TAB, "candidates_tier1_frozen.csv"))
prom_t1 <- unique(t1$promoter_gene_manifest[!is.na(t1$promoter_gene_manifest)])

## ---------------------------------------------------------------- A. data
me <- readRDS(file.path(RDS, "methylation_qc.rds"))
P <- me$promoter; S <- me$samples; pp <- me$promoter_pairs; rm(me); invisible(gc())
y <- as.integer(S$group == "Tumor"); pid <- S$patient
log_msg("TCGA training set:", sum(y == 1), "tumours,", sum(y == 0), "normals,", nrow(P), "promoter genes")

make_folds <- function(seed, k = 5) {
  set.seed(seed); pts <- unique(pid); hasN <- pts %in% pid[y == 0]
  f <- integer(length(pts)); f[hasN] <- sample(rep(1:k, length.out = sum(hasN))); f[!hasN] <- sample(rep(1:k, length.out = sum(!hasN)))
  f[match(pid, pts)]
}
select_top <- function(X, yy, n = 100) {
  fit <- eBayes(lmFit(toM(X), model.matrix(~ yy)))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "P")
  db <- rowMeans(X[rownames(tt), yy == 1, drop = FALSE]) - rowMeans(X[rownames(tt), yy == 0, drop = FALSE])
  head(rownames(tt)[abs(db) >= METH_DB], n)
}
fit_models <- function(Xtr, ytr) {   # Xtr: samples x features (beta)
  set.seed(11)                         # fixed seed: inner CV folds do not depend on call order
  mu <- colMeans(Xtr); sdv <- apply(Xtr, 2, sd); sdv[sdv == 0] <- 1
  Z <- scale(Xtr, mu, sdv)
  en <- cv.glmnet(Z, ytr, family = "binomial", alpha = 0.5, nfolds = 5, type.measure = "auc")
  rf <- ranger(x = as.data.frame(Z), y = factor(ytr), probability = TRUE, num.trees = 500, importance = "permutation", seed = 1)
  dtr <- xgb.DMatrix(Z, label = ytr)
  prm <- list(objective = "binary:logistic", eval_metric = "auc", max_depth = 3, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8)
  cvx <- xgb.cv(params = prm, data = dtr, nrounds = 400, nfold = 5, early_stopping_rounds = 25, verbose = 0)
  nr <- max(10, cvx$early_stop$best_iteration %||% which.max(cvx$evaluation_log$test_auc_mean))
  xg <- xgb.train(params = prm, data = dtr, nrounds = nr, verbose = 0)
  set.seed(1); nn <- nnet(Z, ytr, size = 8, decay = 0.05, maxit = 1000, entropy = TRUE, trace = FALSE, MaxNWts = 100000)
  list(mu = mu, sd = sdv, features = colnames(Xtr), en = en, rf = rf, xg = xg, nn = nn)
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
predict_models <- function(m, X) {
  X <- X[, m$features, drop = FALSE]
  for (j in seq_len(ncol(X))) X[is.na(X[, j]), j] <- m$mu[j]          # impute with TRAINING means
  Z <- scale(X, m$mu, m$sd)
  data.table(`Elastic-net logistic` = as.numeric(predict(m$en, Z, s = "lambda.1se", type = "response")),
             `Random forest` = predict(m$rf, as.data.frame(Z))$predictions[, "1"],
             `Gradient boosting` = predict(m$xg, xgb.DMatrix(Z)),
             `Neural network (1 hidden layer)` = as.numeric(predict(m$nn, Z)))
}
auc1 <- function(yy, p) as.numeric(pROC::auc(pROC::roc(yy, p, quiet = TRUE, direction = "<")))

## ---------------------------------------------------------------- A1. nested CV
cv_file <- file.path(TAB, "ml_diagnostic_cv_folds.csv")
use_cached <- "--use-cached-cv" %in% commandArgs(trailingOnly = TRUE) && file.exists(cv_file)
cv_rows <- list(); oof <- list()
if (!use_cached) for (rep in 1:3) {
  folds <- make_folds(1000 + rep)
  for (k in 1:5) {
    tr <- folds != k; te <- folds == k
    feats <- list(`Data-driven (selected in fold)` = select_top(P[, tr], y[tr]),
                  `Knowledge-driven (Tier 1, optimistic)` = intersect(prom_t1, rownames(P)))
    for (fs in names(feats)) {
      m <- fit_models(t(P[feats[[fs]], tr, drop = FALSE]), y[tr])
      pr <- predict_models(m, t(P[, te, drop = FALSE]))
      for (mod in names(pr)) cv_rows[[length(cv_rows) + 1]] <- data.table(repeat_ = rep, fold = k, feature_set = fs, model = mod,
                                   n_features = length(feats[[fs]]), auc = auc1(y[te], pr[[mod]]))
      oof[[length(oof) + 1]] <- cbind(data.table(repeat_ = rep, feature_set = fs, sample = S$barcode[te], y = y[te]), pr)
    }
    log_msg("CV repeat", rep, "fold", k, "done")
  }
}
cv <- if (use_cached) { log_msg("using cached CV results (--use-cached-cv)"); fread(cv_file) } else rbindlist(cv_rows)
cvs <- cv[, .(mean_auc = mean(auc), sd_auc = sd(auc), min_auc = min(auc), folds = .N, n_features = round(mean(n_features))), by = .(feature_set, model)]
write_tab(cv, "ml_diagnostic_cv_folds.csv"); write_tab(cvs, "ml_diagnostic_cv_summary.csv"); print(cvs)

## ---------------------------------------------------------------- A2. external test GSE69914
mf <- file.path(EXT, "geo", "GSE69914_series_matrix.txt.gz")
ext_rows <- list(); roc_pts <- list(); imp <- list()
if (file.exists(mf)) {
  allp <- file.path(EXT, "geo", "GSE69914_all_promoter_probes.tsv")
  if (!file.exists(allp)) {
    pf <- file.path(EXT, "geo", "GSE69914_all_promoter_probe_ids.txt"); writeLines(unique(pp$probe), pf)
    system(sprintf("gzip -dc '%s' | awk -v pf='%s' 'BEGIN{while((getline l < pf)>0) k[\"\\\"\" l \"\\\"\"]=1} /^\"ID_REF\"/{print;next} ($1 in k){print}' > '%s'", mf, pf, allp))
  }
  hdr <- system(sprintf("gzip -dc '%s' | head -100 | grep '^!Sample_characteristics_ch1'", mf), intern = TRUE)
  status <- as.integer(sub(".*: *", "", gsub('"', "", strsplit(hdr[grepl("status\\(", hdr)], "\t")[[1]][-1])))
  B <- fread(allp); ids <- B[[1]]; B <- as.matrix(B[, -1]); rownames(B) <- ids
  ppx <- pp[probe %in% rownames(B)]
  final_feats <- list(`Data-driven (selected in fold)` = select_top(P, y), `Knowledge-driven (Tier 1, optimistic)` = intersect(prom_t1, rownames(P)))
  need <- unique(unlist(final_feats)); ppx <- ppx[gene %in% need]
  G <- t(vapply(split(ppx$probe, ppx$gene), function(pr) colMeans(B[pr, , drop = FALSE], na.rm = TRUE), numeric(ncol(B))))
  G[!is.finite(G)] <- NA
  for (fs in names(final_feats)) {
    f <- intersect(final_feats[[fs]], rownames(G))
    m <- fit_models(t(P[f, , drop = FALSE]), y)
    saveRDS(m, file.path(RDS, paste0("ml_final_", gsub("[^A-Za-z]+", "_", fs), ".rds")))
    imp[[fs]] <- data.table(feature_set = fs, gene = f,
      enet_coef = as.numeric(coef(m$en, s = "lambda.1se"))[-1], rf_permutation_importance = m$rf$variable.importance[f])
    for (cmp in list(c(2, 0, "Cancer vs healthy-donor breast"), c(2, 1, "Cancer vs normal-adjacent"))) {
      keep <- status %in% as.integer(cmp[1:2]); yy <- as.integer(status[keep] == as.integer(cmp[1]))
      pr <- predict_models(m, t(G[f, keep, drop = FALSE]))
      for (mod in names(pr)) {
        r <- pROC::roc(yy, pr[[mod]], quiet = TRUE, direction = "<"); ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
        ext_rows[[length(ext_rows) + 1]] <- data.table(feature_set = fs, model = mod, comparison = cmp[3], n_cancer = sum(yy == 1), n_reference = sum(yy == 0),
          n_features_used = length(f), auc = ci[2], ci_low = ci[1], ci_high = ci[3])
        roc_pts[[length(roc_pts) + 1]] <- data.table(feature_set = fs, model = mod, comparison = cmp[3], fpr = 1 - r$specificities, tpr = r$sensitivities)
      }
    }
  }
  ext <- rbindlist(ext_rows); write_tab(ext, "ml_diagnostic_external_GSE69914.csv"); print(ext)
  fwrite(rbindlist(roc_pts), file.path(TAB, "ml_diagnostic_external_roc_points.csv"))
  write_tab(rbindlist(imp), "ml_diagnostic_feature_importance.csv")
}

writeLines(capture.output(sessionInfo()), file.path(LOG, "sessionInfo_17.txt"))
