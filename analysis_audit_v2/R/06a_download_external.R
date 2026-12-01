###############################################################################
# 06a_download_external.R
# Downloads EXTRA public data used for adjustment and independent validation.
# Each file is skipped if already present (no re-downloads).
#   tcga     cBioPortal TCGA-BRCA PanCancer Atlas: gene-level log2 copy number
#            and curated clinical endpoints (same TCGA patients -> covariate /
#            outcome data, NOT validation)
#   cptac    cBioPortal CPTAC-BRCA 2020 (Krug et al., Cell 2020): proteome + RNA
#   geo      GEO GSE15852, GSE42568 (expression arrays), GSE69914 (450K),
#            GSE22250, GSE71363 (5-aza-dC-treated breast cancer cell lines)
#   metabric cBioPortal METABRIC: promoter methylation (RRBS), expression
#            microarray, clinical/survival (independent cohort)
#   ccle     CCLE (Broad legacy portal): RRBS promoter (TSS +/-1 kb) methylation
#            and RNA-seq RPKM of cancer cell lines (cell-model evidence)
# Usage: Rscript 06a_download_external.R [group ...]   (default: all groups)
###############################################################################
source("analysis_audit_v2/R/_config.R")
dl <- function(url, dest) {
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  if (file.exists(dest) && file.size(dest) > 0) { log_msg("present:", basename(dest)); return(invisible(dest)) }
  log_msg("downloading", url)
  tmp <- paste0(dest, ".part")
  if (nzchar(Sys.which("curl"))) {        # resumable, retried download (large GEO matrices)
    st <- system2("curl", c("-sS", "-L", "--retry", "10", "--retry-delay", "5", "-C", "-", "-o", shQuote(tmp), shQuote(url)))
    if (st != 0) stop("download failed (curl exit ", st, "): ", url)
  } else utils::download.file(url, tmp, mode = "wb", quiet = TRUE, method = "libcurl")
  file.rename(tmp, dest); log_msg("saved", dest, round(file.size(dest) / 1e6, 1), "MB")
}
lfs <- "https://media.githubusercontent.com/media/cBioPortal/datahub/master/public"
raw <- "https://raw.githubusercontent.com/cBioPortal/datahub/master/public"
groups <- commandArgs(trailingOnly = TRUE)
if (!length(groups)) groups <- c("tcga", "cptac", "geo", "metabric", "ccle")

if ("tcga" %in% groups) {
  tc <- file.path(EXT, "cbioportal_tcga_brca_pancan_atlas_2018")
  for (f in c("data_log2_cna.txt", "data_clinical_patient.txt", "data_clinical_sample.txt")) dl(file.path(lfs, "brca_tcga_pan_can_atlas_2018", f), file.path(tc, f))
  for (f in c("meta_log2_cna.txt", "meta_study.txt")) dl(file.path(raw, "brca_tcga_pan_can_atlas_2018", f), file.path(tc, f))
  # receptor status (ER/PR by IHC, HER2 by IHC/FISH) for the prespecified TNBC analysis
  dl(file.path(lfs, "brca_tcga", "data_clinical_patient.txt"), file.path(EXT, "cbioportal_brca_tcga_legacy", "data_clinical_patient.txt"))
}
if ("cptac" %in% groups) {
  cp <- file.path(EXT, "cbioportal_brca_cptac_2020")
  for (f in c("data_protein_quantification.txt", "data_mrna_seq_fpkm.txt", "data_clinical_patient.txt",
              "data_clinical_sample.txt", "data_log2_cna.txt")) dl(file.path(lfs, "brca_cptac_2020", f), file.path(cp, f))
  for (f in c("meta_protein_quantification.txt", "meta_mrna_seq_fpkm.txt", "meta_study.txt", "README.md"))
    dl(file.path(raw, "brca_cptac_2020", f), file.path(cp, f))
}
if ("geo" %in% groups) {
  geo <- file.path(EXT, "geo")
  dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15852/matrix/GSE15852_series_matrix.txt.gz", file.path(geo, "GSE15852_series_matrix.txt.gz"))
  dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42568/matrix/GSE42568_series_matrix.txt.gz", file.path(geo, "GSE42568_series_matrix.txt.gz"))
  dl("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL96/annot/GPL96.annot.gz", file.path(geo, "GPL96.annot.gz"))
  dl("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", file.path(geo, "GPL570.annot.gz"))
  dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE69nnn/GSE69914/matrix/GSE69914_series_matrix.txt.gz", file.path(geo, "GSE69914_series_matrix.txt.gz"))
  # 5-aza-2'-deoxycytidine-treated breast cancer cell lines (demethylation re-expression test)
  dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE22nnn/GSE22250/matrix/GSE22250_series_matrix.txt.gz", file.path(geo, "GSE22250_series_matrix.txt.gz"))
  dl("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71363/matrix/GSE71363_series_matrix.txt.gz", file.path(geo, "GSE71363_series_matrix.txt.gz"))
}
if ("metabric" %in% groups) {
  mb <- file.path(EXT, "cbioportal_brca_metabric")
  for (f in c("data_clinical_patient.txt", "data_clinical_sample.txt", "data_methylation_promoters_rrbs.txt",
              "data_mrna_illumina_microarray.txt")) dl(file.path(lfs, "brca_metabric", f), file.path(mb, f))
  for (f in c("meta_methylation_promoters_rrbs.txt", "meta_mrna_illumina_microarray.txt", "meta_study.txt"))
    dl(file.path(raw, "brca_metabric", f), file.path(mb, f))
}
if ("ccle" %in% groups) {
  cc <- file.path(EXT, "ccle_legacy")
  dl("https://data.broadinstitute.org/ccle/CCLE_RRBS_TSS1kb_20181022.txt.gz", file.path(cc, "CCLE_RRBS_TSS1kb_20181022.txt.gz"))
  dl("https://data.broadinstitute.org/ccle/CCLE_RNAseq_genes_rpkm_20180929.gct.gz", file.path(cc, "CCLE_RNAseq_genes_rpkm_20180929.gct.gz"))
  dl("https://data.broadinstitute.org/ccle/Cell_lines_annotations_20181226.txt", file.path(cc, "Cell_lines_annotations_20181226.txt"))
}
log_msg("external downloads complete for:", paste(groups, collapse = ", "))
