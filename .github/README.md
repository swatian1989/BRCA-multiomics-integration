# Breast cancer multi-omics: covariate-adjusted methylation–expression integration with independent validation

This repository contains the code of a reproducible R pipeline for patient-matched TCGA-BRCA analysis. It integrates RNA-seq, Illumina 450K DNA methylation and RPPA protein data. The pipeline also runs independent replication in GEO (GSE15852, GSE42568, GSE69914), METABRIC and CPTAC-BRCA 2020, cell-model evidence from CCLE and from 5-aza-2′-deoxycytidine-treated breast cancer lines (GSE22250, GSE71363), cell-type deconvolution (EpiDISH), a prespecified triple-negative breast cancer (TNBC) subgroup analysis and machine-learning analyses.

**Results are not published here.** Running the pipeline writes all tables and figures to `analysis_audit_v2/tables/` and `analysis_audit_v2/figures/` on your computer.

> **Status:** research code supporting a manuscript in preparation. All results are observational. Candidate genes are not validated biomarkers or drivers.

## Repository layout

| Path | Contents |
|---|---|
| `analysis_audit_v2/MASTER_BRCA_multiomics.R` | **One master script.** It runs the whole corrected pipeline. |
| `analysis_audit_v2/R/` | Numbered pipeline steps. `_config.R` holds the paths and prespecified thresholds. |
| `analysis_audit_v2/README.md` | The audit of the original analysis, the errors found and how they were fixed. |
| `01_…04_*.R`, `README.md` | **Original** scripts, kept unchanged for provenance. |

## Reproduce

1. Install R 4.3 or later. Package versions used here are listed in `analysis_audit_v2/logs/sessionInfo_master.txt`.
2. Clone this repository. Raw GDC files (`GDCdata/`, about 16 GB) and intermediate objects are not included. The pipeline downloads any GDC files that are missing and reuses files already on disk.
3. From the project folder, run:

   ```
   Rscript analysis_audit_v2/MASTER_BRCA_multiomics.R
   ```

   Step `06a` downloads the external cohorts once. Each step runs in a fresh R session and writes a log to `analysis_audit_v2/logs/`.

## Evidence sources are never mixed

Columns in `final_evidence_table_by_source.csv` carry a prefix that names their source:

| Prefix | Source |
|---|---|
| `TCGA_` | Patient-matched TCGA |
| `RPPA_` | TCGA RPPA, same cohort |
| `EXT_` | Independent cohorts with no TCGA patients |
| `MODEL_` | CCLE cell lines |
| `SURV_` | Exploratory survival analyses |

A Ribo-seq file in the original project was placeholder data. It is excluded and reported as not available.

## Data sources

The analysis uses these public resources:

- **TCGA-BRCA:** GDC.
- **cBioPortal:** brca_tcga_pan_can_atlas_2018, brca_metabric and brca_cptac_2020.
- **GEO:** GSE15852, GSE42568 and GSE69914.
- **CCLE:** the Broad Institute legacy portal.

Please cite the original data publications listed in the manuscript.
