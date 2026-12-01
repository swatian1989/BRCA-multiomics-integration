# analysis_audit_v2 — audit, corrected reanalysis and validation

This folder holds the audit of the original BRCA multi-omics project and the corrected pipeline. Nothing outside this folder was modified, except two new repository files at the project root: `.gitignore` and `.github/README.md`.

**Run everything:** set the working directory to `BRCA_multiomics_R_project`, then run:

```r
source("analysis_audit_v2/MASTER_BRCA_multiomics.R")
```

To run selected steps from the command line:

```
Rscript analysis_audit_v2/MASTER_BRCA_multiomics.R 07 09 10
```

## 1. What the original project had completed

| Stage | Status | Evidence |
|---|---|---|
| TCGA-BRCA RNA-seq downloaded | Done: 1,224 STAR count files on disk | `GDCdata/.../Gene_Expression_Quantification` |
| TCGA-BRCA 450K methylation downloaded | Done: 890 samples | `GDCdata/.../Methylation_Beta_Value`; `rds/brca_methylation.rds` loads |
| TCGA-BRCA RPPA downloaded | Done: 919 samples, 487 antibodies | `rds/brca_rppa.rds` loads |
| Saved RNA object | **Unusable**: `brca_rna_se.rds` is truncated, and R fails with "error reading from connection" | step 01 log |
| RNA/methylation matching | Done and **verified correct** at patient and sample-type level | `tables/verification_original_vs_rebuilt.csv` |
| DESeq2, limma DMP, methylation–expression correlation | Run, unadjusted, with no pairing | original `tables/` |
| Candidate tiers | Run, but **contain two logic errors** (see section 2) | `audit_existing_outputs_checks.csv` |
| RPPA analysis | Run; antibody names used as gene symbols and phospho antibodies mixed with total protein | same |
| Ribo-seq | **Not real data**: a 100-gene file with consecutive Ensembl IDs and generic Control/Case labels | `data/riboseq_*` |
| CPTAC protein validation | Not done; no input file | — |
| Independent cohort validation | Not done | — |
| Covariates (age, PAM50, purity, copy number) | Not used in any model | — |
| Publication figures | Made with code that existed only in `.Rhistory`, now saved as `R/original_plotting_code_recovered_from_Rhistory.R` | — |

## 2. Problems found in the original code and how they were fixed

| # | Problem | Consequence | Fix (script) |
|---|---|---|---|
| 1 | Methylation gene labels such as `GENE;GENE` were not split before gene-level summaries | 132,562 probes and 25,137 candidate-table rows never joined to RNA | Gene-specific promoter mapping (02) |
| 2 | Multi-gene probes were assigned to every listed gene's promoter, even when the probe sat in another gene's body | Wrong promoter assignment | Paired Name/Group parsing (02) |
| 3 | The convergent tier required `sign(rho) == -sign(log2FC)` | 472 of 2,868 "convergent" genes had a **positive** methylation–expression correlation | Tier rule requires rho < 0 (07) |
| 4 | The direction-concordance flag was computed but not used, and pooled promoter and gene-body probes | 3,548 of 7,092 tiered genes were direction-discordant | Opposite direction required (07) |
| 5 | Promoter evidence used the minimum probe FDR per gene | Inflated evidence for genes with many probes | Gene-level promoter test (05) |
| 6 | No pairing, age, purity, PAM50 or copy-number adjustment | Confounded estimates | Paired primary models; adjusted partial correlations (04–06) |
| 7 | Male (n = 13) and FFPE samples were kept; sex-chromosome and SNP probes were kept | Technical confounding | Exclusions (02, 03) |
| 8 | Placeholder Ribo-seq results were merged into the patient evidence count | Non-existent evidence entered the ranking | Excluded; Ribo-seq is reported as not available (10) |
| 9 | RPPA: metastatic samples kept, antibody names treated as gene symbols, phospho antibodies mixed with total protein | Mis-mapped protein evidence | Curated mapping table; phospho kept separate (08) |
| 10 | `get_mat()` used `assay(x, choice)` in the local copy; the zip copy uses `assays(x)[[i]]` | Possible failure on some objects | The corrected pipeline reads STAR files directly (01) |

## 3. Evidence sources are kept separate

| Prefix in `final_evidence_table_by_source.csv` | Meaning |
|---|---|
| `TCGA_` | Same TCGA patients: RNA, methylation, within-tumour association, copy number |
| `RPPA_` | TCGA RPPA: same cohort; an antibody panel covering a minority of genes |
| `EXT_` | Independent cohorts with no TCGA patients: GSE15852, GSE42568, GSE69914, CPTAC-BRCA 2020 |
| `MODEL_` | Cell or model Ribo-seq: none available |

## 4. Added analyses (steps 19–22)

| Step | Analysis | Evidence source |
|---|---|---|
| 19 | Re-expression after 5-aza-2′-deoxycytidine in breast cancer cell lines (GSE22250, GSE71363), related to each line's CCLE promoter methylation | Cell model |
| 20 | EpiDISH epithelial, fibroblast and immune fractions, with Tier 1 robustness in association, methylation and RNA models | TCGA |
| 21 | Prespecified TNBC subgroup: TCGA TNBC Tier 1, heterogeneity versus non-TNBC, composition sensitivity, replication in METABRIC and GSE69914 | TCGA, plus independent cohorts |
| 22 | Data-driven shortlist of genes, cell lines and CpG targets for wet-lab validation | TCGA, independent cohorts, CCLE |

## 5. Folder contents

- `R/`: numbered pipeline scripts plus `_config.R`, which holds paths and the prespecified thresholds.
- `tables/`, `figures/` and `logs/`: written by the pipeline when it runs.
- `rds/` and `external_data/`: large intermediate and downloaded files, re-created by the master script.

Results, figures, logs, the manuscript and documentation of results are **not** published in this repository. They are produced locally by running the pipeline.
