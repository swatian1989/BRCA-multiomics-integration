# Breast cancer multi-omics gene discovery in R

This project is a reproducible **discovery and evidence-integration workflow** for candidate breast-cancer genes. It combines TCGA-BRCA DNA methylation, RNA-seq and RPPA protein data, with an optional matched-model RNA/Ribo-seq module and optional CPTAC protein validation.

## What each script does

1. `01_TCGA_methylation_RNA_discovery.R` downloads TCGA-BRCA RNA-seq and 450K methylation from GDC, harmonizes by patient/sample type, tests tumour-vs-normal differences, tests promoter methylation-expression associations in tumours, and ranks candidates.
2. `02_TCGA_RPPA_protein.R` downloads TCGA RPPA protein expression from GDC, tests tumour-vs-normal protein abundance, and exports candidate-gene protein support. RPPA is a limited antibody panel, not deep proteomics.
3. `03_matched_RNA_RiboSeq_translation.R` tests differential translation from **matched RNA-seq and Ribo-seq libraries** in a breast cancer model. It expects gene-level counts and a sample sheet. It must not be run by pairing TCGA RNA with an unrelated model's Ribo-seq.
4. `04_combine_evidence.R` combines the gene-level results. It optionally reads `data/CPTAC_protein_validation.csv` (columns: `symbol`, `logFC`, `padj`) as independent protein evidence. It never joins CPTAC patient rows to TCGA patient rows.

## Run order

Run scripts 01 and 02 in RStudio from this project directory. They download data from the NCI Genomic Data Commons and can require several GB of disk space. Run 03 only if you have a matched RNA/Ribo-seq dataset; then run 04. Each script creates/uses `BRCA_multiomics_results/`.

Recommended R version: 4.3 or newer. Scripts install required Bioconductor packages where possible. First-time setup needs internet access.

## Ribo-seq input files for script 03

Create `data/riboseq_gene_counts.tsv`: tab-delimited, first column `gene_id`, remaining columns are library IDs, rows are genes, values are raw integer counts.

Create `data/riboseq_sample_sheet.csv` with these columns:

```text
sample_id,assay,condition,replicate_id
rep1_control_RNA,RNA,Control,rep1
rep1_control_Ribo,Ribo,Control,rep1
rep1_case_RNA,RNA,Case,rep1
rep1_case_Ribo,Ribo,Case,rep1
```

Repeat for biological replicates. Every `replicate_id` × condition must have one RNA and one Ribo library. Use raw gene-level counts after Ribo-seq QC (read-length distribution, rRNA contamination, mapping, P-site offsets and 3-nt periodicity). The script tests the assay-by-condition interaction, i.e. a translation change beyond the RNA abundance change. For a full read-processing workflow, see [nf-core/riboseq](https://nf-co.re/riboseq/2.0.0/).

## CPTAC proteomics

The project includes matched-cohort TCGA RPPA analysis. For deeper mass-spectrometry proteomics, download the CPTAC-BRCA protein abundance matrix from the [NCI Proteomic Data Commons](https://proteomic.datacommons.cancer.gov/pdc/study/PDC000121), analyze tumour/normal differences **within CPTAC**, and export a gene-level CSV as `data/CPTAC_protein_validation.csv` with columns `symbol`, `logFC`, `padj`. Those results serve as external validation; do not claim CPTAC is patient-matched to TCGA.

## Important interpretation and publication safeguards

- “Candidate” means evidence prioritized for follow-up, not a validated biomarker, driver, or therapeutic target.
- The current differential RNA and methylation models use tumour/normal group only. Add age, PAM50 subtype, purity, batch, treatment, and other relevant covariates before final inference; inspect group balance and sample counts first.
- The core calls genes breast-cancer-associated relative to TCGA normal breast. A claim of breast-cancer specificity needs a prespecified pan-cancer comparison and independent normal tissue reference.
- A true same-sample DNA methylation + RNA + proteome + Ribo-seq analysis requires all assays on the same biological samples. The provided sources do not supply this full stack in TCGA patients. The package therefore keeps direct matched evidence separate from external evidence.
- Review the tables, sample manifest, model assumptions, and `sessionInfo` outputs before interpretation. The pipeline is a starting analysis workflow and requires independent replication and biological validation.

## Data sources and method documentation

- GDC data types and harmonized data: https://gdc.cancer.gov/about-data
- TCGAbiolinks official download/prepare vignette: https://bioconductor.org/packages/release/bioc/vignettes/TCGAbiolinks/inst/doc/download_prepare.html
- GDC RPPA method and fields: https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/RPPA_intro/
- CPTAC-BRCA in the Proteomic Data Commons: https://proteomic.datacommons.cancer.gov/pdc/study/PDC000121
- PDC API and quantification documentation: https://pdc.cancer.gov/pdc/publicapi-documentation
- nf-core Ribo-seq workflow: https://nf-co.re/riboseq/2.0.0/
