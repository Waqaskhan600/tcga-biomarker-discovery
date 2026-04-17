# TCGA Biomarker Discovery Pipeline

A dynamic, reproducible R-based pipeline to query, download, and analyze TCGA RNA-seq datasets to identify biomarkers and pathway activities (e.g., RAS signaling). 

## Overview
This workflow uses gold-standard tools to simplify the process of discovering significant genes and pathways involved in various cancers:
- **`TCGAbiolinks`**: For secure data retrieval from the NCI Genomic Data Commons (GDC).
- **`DESeq2`**: For differential expression statistical modeling.
- **`clusterProfiler` & `org.Hs.eg.db`**: For Gene Set Enrichment Analysis (GSEA).
- **`EnhancedVolcano` & `ggplot2`**: For generating high-quality visualizations.

## Features
- **Automated Pipeline**: Installs missing dependencies, pulls data, performs differential tests, and writes outputs automatically.
- **Customizable Targets**: Easily modify variables inside `tcga_biomarker_discovery.R` to study new diseases (e.g. `TCGA-BRCA`), different clinical outcomes (e.g. Tumor vs Normal, Stage variants), or target pathways (e.g. Wnt, PI3K, specific GO/KEGG references).
- **Comprehensive Outputs**: Extracts full DEG data alongside matched symbols, visualizes them with volcano and GSEA dot plots, and saves outputs cleanly to `/results` and `/plots` directories.

## Contents
- `tcga_biomarker_discovery.R`: The core R script containing the entire automated pipeline.
- `tcga_biomarker_guide.md`: Detailed documentation and a step-by-step interpretation guide.

## Prerequisites
- R (version 4.0 or greater).
- Disk space and memory adequate for downloading bulk RNA-seq data matrixes and generating models.

## Quick Start
Clone the repository and run the main analysis script:
```bash
git clone https://github.com/Waqaskhan600/tcga-biomarker-discovery.R
cd tcga-biomarker-discovery.R
Rscript tcga_biomarker_discovery.R
```

For more advanced instructions and parameters customization, please consult the `tcga_biomarker_guide.md` file.
