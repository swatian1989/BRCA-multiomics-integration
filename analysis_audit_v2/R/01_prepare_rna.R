###############################################################################
# 01_prepare_rna.R
# Rebuild the TCGA-BRCA RNA-seq count matrix from the LOCAL GDC STAR files.
# Why: BRCA_multiomics_results/rds/brca_rna_se.rds is truncated (R cannot read
# it: "error reading from connection"), and matched_inputs.rds lost the full
# aliquot barcodes. Only file metadata are queried from GDC; no data download.
###############################################################################
source("analysis_audit_v2/R/_config.R")
suppressPackageStartupMessages({ library(TCGAbiolinks); library(data.table) })

q <- GDCquery(project = "TCGA-BRCA", data.category = "Transcriptome Profiling",
              data.type = "Gene Expression Quantification", workflow.type = "STAR - Counts",
              sample.type = c("Primary Tumor", "Solid Tissue Normal"))
meta <- as.data.table(getResults(q))
meta[, path := file.path(GDC_DIR, "Transcriptome_Profiling", "Gene_Expression_Quantification", id, file_name)]
meta[, on_disk := file.exists(path)]
log_msg("GDC RNA files listed:", nrow(meta), "| present locally:", sum(meta$on_disk))
if (any(!meta$on_disk)) {   # fetch ONLY files that are missing; files on disk are never re-downloaded
  log_msg("downloading", sum(!meta$on_disk), "missing RNA files from GDC")
  GDCdownload(q, method = "api", files.per.chunk = 20, directory = file.path(PROJ, "GDCdata"))
  meta[, on_disk := file.exists(path)]
}
meta <- meta[on_disk == TRUE]

read_counts <- function(f) {
  x <- fread(f, skip = 1, select = c("gene_id", "gene_name", "gene_type", "unstranded"))
  x[!grepl("^N_", gene_id)]
}
first <- read_counts(meta$path[1])
genes <- first[, .(gene_id, gene_name, gene_type)]
mat <- matrix(NA_integer_, nrow(genes), nrow(meta), dimnames = list(genes$gene_id, meta$cases))
for (i in seq_len(nrow(meta))) {
  x <- read_counts(meta$path[i])
  stopifnot(identical(x$gene_id, genes$gene_id))
  mat[, i] <- as.integer(x$unstranded)
  if (i %% 200 == 0) log_msg("read", i, "files")
}
stopifnot(!anyNA(mat))

samples <- meta[, .(barcode = cases, file_id = id, sample_type,
                    patient = patient_id(cases), group = group_of(cases),
                    vial = vial_code(cases), plate = plate_id(cases), tss = tss_id(cases))]
saveRDS(list(counts = mat, genes = genes, samples = samples), file.path(RDS, "rna_all_counts.rds"))
write_tab(samples, "rna_all_samples.csv")
log_msg("RNA matrix:", nrow(mat), "genes x", ncol(mat), "samples; GENCODE",
        sub(".*gene-model: ", "", readLines(meta$path[1], n = 1)))
