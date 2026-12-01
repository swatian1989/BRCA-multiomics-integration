###############################################################################
# _config.R  - shared paths, thresholds and helpers for analysis_audit_v2.
# Every script is run with the working directory set to the project folder
# (BRCA_multiomics_R_project). Original files are only ever READ.
###############################################################################
options(timeout = 3600, stringsAsFactors = FALSE)
set.seed(20261201)

PROJ      <- normalizePath(".")
AUDIT     <- file.path(PROJ, "analysis_audit_v2")
ORIG_RDS  <- file.path(PROJ, "BRCA_multiomics_results", "rds")
GDC_DIR   <- file.path(PROJ, "GDCdata", "TCGA-BRCA")
RDS       <- file.path(AUDIT, "rds")        # large intermediate objects (not on GitHub)
TAB       <- file.path(AUDIT, "tables")
FIG       <- file.path(AUDIT, "figures")
LOG       <- file.path(AUDIT, "logs")
EXT       <- file.path(AUDIT, "external_data")  # downloaded validation data (not on GitHub)
for (d in c(RDS, TAB, FIG, LOG, EXT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(file.path(PROJ, "analysis_audit_v2", "R", "_config.R")))
  stop("Run from the project folder that contains analysis_audit_v2/.")

## Prespecified thresholds (fixed before the corrected analyses were run) -----
FDR         <- 0.05   # Benjamini-Hochberg, every genome-wide test
RNA_LFC     <- 1      # |log2 fold change| for RNA tumour vs normal
METH_DB     <- 0.10   # |delta beta| for promoter methylation tumour vs normal
PROMOTER_RE <- "TSS200|TSS1500|5'UTR|1stExon"

## TCGA barcode helpers ---------------------------------------------------------
patient_id   <- function(x) substr(as.character(x), 1, 12)
sample_code  <- function(x) substr(as.character(x), 14, 15)
vial_code    <- function(x) substr(as.character(x), 16, 16)
plate_id     <- function(x) substr(as.character(x), 22, 25)
tss_id       <- function(x) substr(as.character(x), 6, 7)
group_of     <- function(x) {
  z <- sample_code(x)
  ifelse(z == "01", "Tumor", ifelse(z == "11", "Normal", NA_character_))
}
## One aliquot per patient and group: the alphabetically first full barcode,
## i.e. vial A before B, then lowest portion/analyte. Same rule as the original
## script, now applied to full barcodes and logged.
pick_one <- function(barcodes) {
  d <- data.frame(barcode = barcodes, patient = patient_id(barcodes),
                  group = group_of(barcodes))
  d <- d[!is.na(d$group), ]
  d <- d[order(d$patient, d$group, d$barcode), ]
  d$keep <- !duplicated(paste(d$patient, d$group))
  d
}
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")
write_tab <- function(x, name) {
  f <- file.path(TAB, name); data.table::fwrite(x, f); log_msg("wrote", f); invisible(f)
}
