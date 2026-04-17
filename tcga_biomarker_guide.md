# TCGA Biomarker Discovery Guide: Identifying Stage and RAS Pathway Biomarkers

This guide explains how to use the dynamic R script (`tcga_biomarker_discovery.R`) to identify gene and pathway biomarkers (including RAS activity) in The Cancer Genome Atlas (TCGA) datasets.

## Table of Contents
1. [Prerequisites](#1-prerequisites)
2. [Code Structure Breakdown](#2-code-structure-breakdown)
3. [How to Customize the Script](#3-how-to-customize-the-script)
4. [Interpreting the Results](#4-interpreting-the-results)

---

## 1. Prerequisites
This workflow requires R (version 4.0+) and an active internet connection to download datasets directly from the GDC portal.

The script automatically checks for and installs these necessary packages:
- **`TCGAbiolinks`**: To query and securely download data from GDC.
- **`DESeq2`**: For gold-standard Differential Gene Expression (DGE) statistical modeling.
- **`clusterProfiler` & `org.Hs.eg.db`**: To compute pathway enrichment (GSEA) and map gene annotations.
- **`EnhancedVolcano` & `ggplot2`**: To graphically represent high-impact biomarkers.

> [!WARNING]
> Downloading TCGA RNA-Seq cohorts can consume substantial space on your machine. Depending on the cancer type and cohort size, it might take 1GB–5GB of space and significant RAM to build model matrices.

---

## 2. Code Structure Breakdown

### A. Dynamic Parameters
At the top of the file, we declare global variables:
```R
PROJECT_ID <- "TCGA-COAD"
COMPARISON_VAR <- "definition"
```
These control the specific dataset fetched and the clinical metadata field we perform differential analysis on. By default, `definition` distinguishes between "Primary solid Tumor" and "Solid Tissue Normal".

### B. Data Query and Download
```R
query <- GDCquery(...)
GDCdownload(query)
se <- GDCprepare(query)
```
This section calls the GDC API. `TCGA-COAD` retrieves the Colon Adenocarcinoma dataset. The final `se` item is a `SummarizedExperiment` object mapping genetic count data to corresponding patient clinical profiles.

### C. Differential Expression (DESeq2)
Once clinical data (`col_data`) and read counts (`counts`) are extracted, genes with ultra-low representation are filtered out to boost computational efficiency. `DESeq2` looks at the variance per gene to calculate significance profiles:
```R
dds <- DESeqDataSetFromMatrix(countData = counts, colData = col_data, design = as.formula("~ definition"))
dds <- DESeq(dds)
```
Genes reporting a negative Log2 Fold Change coupled with a `padj < 0.05` denote suppression in the tumor condition, while positive Log2 Fold Changes point directly to putative upregulated potential biomarkers.

### D. Finding Specific Target Pathways (e.g., RAS Path)
For RAS signaling discovery, looking at individual genes can miss the big picture. We run **Gene Set Enrichment Analysis (GSEA)** on our differentially ranked gene list to assess biological cascades:
```R
gse_go <- gseGO(...)
```
Once computed, a `grep` (text filter) highlights any Gene Ontology terms related specifically to **RAS** processes.

---

## 3. How to Customize the Script

This script was designed to adapt seamlessly to different biomarker exploration needs:

1. **Change the Target Disease:**
   If you want to study Breast Cancer or Lung Squamous Cell Carcinoma instead:
   Change `PROJECT_ID <- "TCGA-COAD"` to `"TCGA-BRCA"` or `"TCGA-LUSC"`.

2. **Change the Comparative Variable (Look for Stage biomarkers):**
   If you want genes tracking late-stage transitions rather than benign vs. malignant:
   - Make sure your query allows multiple tumor stages.
   - Change `COMPARISON_VAR <- "definition"` to `COMPARISON_VAR <- "tumor_stage"`.
   - Add a filtering step above `DESeqDataSetFromMatrix` to subset to two specific stages:
     ```R
     # Example: keep only Stage I and Stage IV
     col_data <- col_data[col_data$tumor_stage %in% c("Stage I", "Stage IV"), ]
     # Match the count columns appropriately
     counts <- counts[, rownames(col_data)]
     ```

3. **Sub-Select Mutational Profiles (Advanced):**
   If you want to find biomarkers specifically for *KRAS mutant* populations, you would pull MAF (Mutation Annotation Format) data using `GDCquery_Maf()`, isolate patient barcodes with a `KRAS` variant, create a new binary column in your `col_data` (`KRAS_Mutated: YES/NO`), and set `COMPARISON_VAR <- "KRAS_Mutated"`.

---

## 4. Interpreting the Results

Running this procedure generates outputs in two localized folders: `/results/` and `/plots/`.

### The Output Files
- **`*_DESeq2_results.csv`**: Contains every single gene mapped statistically. Sort by `padj` (ascending) and `log2FoldChange` (descending) to find primary biomarker targets.
- **`*_GSEA_Results.csv`**: All enriched human biological pathways in the tested cohort.
- **`*_RAS_Pathway_Results.csv`**: A pre-filtered subset of `GSEA_Results` singling out RAS transduction elements. A positive NES (Normalized Enrichment Score) dictates an overactive RAS pathway in the tumor sets.

### The Plots
- **Volcano Plot (`*_Volcano_Plot.pdf`)**: A scatter plot representing significance against fold change. The genes floating in the top left and top right corners are your best standalone specific biomarkers.
- **GSEA Dotplot (`*_GSEA_Dotplot.pdf`)**: Highlights the top 15 most dysregulated holistic pathways (like RAS signaling or Immune activation). The size of the dot correlates to the magnitude of the signal sequence cascade.
