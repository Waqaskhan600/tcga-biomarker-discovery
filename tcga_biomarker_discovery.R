# ==========================================================================================
# Dynamic Biomarker Discovery Pipeline for TCGA Data
#
# Description:
# This script is designed to query, download, and analyze TCGA RNA-seq data
# to identify biomarkers and pathway activities (e.g., RAS signaling).
# It uses TCGAbiolinks for data retrieval, DESeq2 for differential expression,
# and clusterProfiler for Gene Set Enrichment Analysis (GSEA).
#
# ==========================================================================================

# Set working directory to project location to prevent saving to Home folder
setwd("/media/user/New_Volume/biomarker")

# 1. Install & Load Required Packages
# ------------------------------------------------------------------------------------------
install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
      }
      BiocManager::install(pkg, update = FALSE)
    }
  }
}

required_pkgs <- c(
  "TCGAbiolinks", "SummarizedExperiment", "DESeq2",
  "clusterProfiler", "org.Hs.eg.db", "enrichplot",
  "ggplot2", "dplyr", "EnhancedVolcano"
)
install_if_missing(required_pkgs)

library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(EnhancedVolcano)

# 2. Configuration & Parameters (Dynamic inputs)
# ------------------------------------------------------------------------------------------
# You can change these parameters to work with other datasets or comparisons.
PROJECT_ID <- "TCGA-COAD" # Example: TCGA-COAD, TCGA-BRCA, etc.
DATA_CATEGORY <- "Transcriptome Profiling"
DATA_TYPE <- "Gene Expression Quantification"
WORKFLOW_TYPE <- "STAR - Counts"

# --- Comparison Setup ---
COMPARISON_VAR <- "sample_type" # Options: "sample_type" (Tumor vs Normal), "tumor_stage"

# Specify the two groups to compare as c("Condition_1", "Condition_2").
# DESeq2 will calculate the change of Condition_1 OVER Condition_2 (Condition_2 is the baseline).
# Default (Tumor vs Normal): c("Primary Tumor", "Solid Tissue Normal")
# Stage Example (Stage IV vs I): c("Stage IV", "Stage I")
TARGET_GROUPS <- c("Primary Tumor", "Solid Tissue Normal")

# --- Pathway Focus Setup ---
# Search term to isolate specific pathways at the end (Regex supported, e.g., "Ras|RAS" or "Wnt|WNT")
TARGET_PATHWAY_KEYWORD <- "Ras|MAPK|PI3K|Akt|mTOR|Wnt|beta-catenin|JAK|STAT|Notch|Hedgehog|TGF|p53|NF-kB"

# Create output directories
dir.create("results", showWarnings = FALSE)
dir.create("plots", showWarnings = FALSE)


# 3. Query, Download, and Prepare Data
# ------------------------------------------------------------------------------------------
se_filename <- paste0("results/", PROJECT_ID, "_SE_data.rds")

if (file.exists(se_filename)) {
  message("--> Data already exists locally. Loading SummarizedExperiment object from cache...")
  se <- readRDS(se_filename)
} else {
  message("--> Querying GDC for project: ", PROJECT_ID)
  query <- GDCquery(
    project = PROJECT_ID,
    data.category = DATA_CATEGORY,
    data.type = DATA_TYPE,
    workflow.type = WORKFLOW_TYPE
    # To speed up testing, you can uncomment the next line to pull a smaller subset of samples
    # barcode = c("TCGA-...-01A", ...)
  )

  # Download the data (requires internet connection & disk space)
  message("--> Downloading data...")
  GDCdownload(query, method = "api")

  # Prepare data into a SummarizedExperiment object
  message("--> Preparing SummarizedExperiment object...")
  se <- GDCprepare(query)

  # Save object locally to skip download next time
  message("--> Saving SummarizedExperiment object locally...")
  saveRDS(se, file = se_filename)
}

# 4. Filter and Preprocess for DESeq2
# ------------------------------------------------------------------------------------------
# Extract colData (clinical info)
col_data <- as.data.frame(colData(se))
View(col_data <- as.data.frame(colData(se)))

# Subset data to ONLY include our two target groups
col_data <- col_data[col_data[[COMPARISON_VAR]] %in% TARGET_GROUPS, ]

# Format groups as factors, drop extra data, and set reference baseline
col_data[[COMPARISON_VAR]] <- droplevels(as.factor(col_data[[COMPARISON_VAR]]))
col_data[[COMPARISON_VAR]] <- relevel(col_data[[COMPARISON_VAR]], ref = TARGET_GROUPS[2])

# Subset counts to match the filtered patients
counts <- assay(se, "unstranded")
counts <- counts[, rownames(col_data)]

# Remove rows with zero or very low variance to speed up processing
keep <- rowSums(counts >= 10) >= 3
counts <- counts[keep, ]

# Create DESeqDataSet object
message(paste("--> Designing DESeq2 contrast using", COMPARISON_VAR))
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = col_data,
  design = as.formula(paste("~", COMPARISON_VAR))
)

# 5. Differential Expression Analysis (DGE) with DESeq2
# ------------------------------------------------------------------------------------------
message("--> Running DESeq2 Analysis (This may take a while)...")
dds <- DESeq(dds)
res <- results(dds)

# Summary of results
message("--> DESeq2 Results Summary:")
summary(res)

# Convert results to dataframe and drop NAs
res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column(var = "Ensembl_ID") %>%
  filter(!is.na(padj))

# Map Ensembl IDs to Gene Symbols
res_df$Symbol <- mapIds(org.Hs.eg.db,
  keys = gsub("\\..*", "", res_df$Ensembl_ID), # Remove version numbers
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Save DESeq2 results
write.csv(res_df, file = paste0("results/", PROJECT_ID, "_DESeq2_results.csv"), row.names = FALSE)

# 6. Single-Gene Biomarker Visualization (Volcano Plot)
# ------------------------------------------------------------------------------------------
message("--> Generating Volcano Plot...")
pdf(paste0("plots/", PROJECT_ID, "_Volcano_Plot.pdf"), width = 10, height = 8)
EnhancedVolcano(res_df,
  lab = res_df$Symbol,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1.0,
  title = paste("Differential Expression in", PROJECT_ID),
  subtitle = paste("Contrast based on:", COMPARISON_VAR),
  pointSize = 3.0,
  labSize = 5.0
)
dev.off()


# 7. Pathway Biomarker Discovery: Gene Set Enrichment Analysis (GSEA)
# ------------------------------------------------------------------------------------------
message("--> Preparing for Gene Set Enrichment Analysis (GSEA)...")
# Create a ranked list of genes based on Log2FoldChange, removing duplicates
res_df_unique <- res_df %>%
  mutate(base_ensembl = gsub("\\..*", "", Ensembl_ID)) %>%
  group_by(base_ensembl) %>%
  slice_max(order_by = abs(log2FoldChange), n = 1, with_ties = FALSE) %>%
  ungroup()

gene_list <- res_df_unique$log2FoldChange
names(gene_list) <- res_df_unique$base_ensembl
gene_list <- sort(gene_list, decreasing = TRUE)

# Perform GSEA using Gene Ontology (Biological Process)
# Includes RAS signaling pathways (e.g., regulation of Ras protein signal transduction)
message("--> Running GSEA for Gene Ontology (BP)...")
gse_go <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  keyType = "ENSEMBL",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  eps = 0,
  nPermSimple = 10000,
  verbose = FALSE
)

# Convert Gene IDs to Gene Symbols in the GSEA results
gse_go <- setReadable(gse_go, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL")

# Save GSEA results
write.csv(as.data.frame(gse_go), file = paste0("results/", PROJECT_ID, "_GSEA_Results.csv"))

# Focus specifically on target pathways
target_pathways <- gse_go@result %>% filter(grepl(TARGET_PATHWAY_KEYWORD, Description, ignore.case = TRUE))
message("--> Identified Target Pathways matching '", TARGET_PATHWAY_KEYWORD, "':")
print(target_pathways[, c("ID", "Description", "NES", "p.adjust")])

if (nrow(target_pathways) > 0) {
  # Create a clean filename replacing special symbols in your keyword
  safe_pw_name <- gsub("\\|", "_", TARGET_PATHWAY_KEYWORD)
  write.csv(target_pathways, file = paste0("results/", PROJECT_ID, "_", safe_pw_name, "_Pathway_Results.csv"), row.names = FALSE)
} else {
  message("--> Notice: No statistically significant pathways matching '", TARGET_PATHWAY_KEYWORD, "' were enriched in this comparison.")
}

# Generate GSEA Dotplot
message("--> Generating GO GSEA Dotplot...")
pdf(paste0("plots/", PROJECT_ID, "_GO_GSEA_Dotplot.pdf"), width = 10, height = 8)
print(dotplot(gse_go, showCategory = 15, title = "Top Enriched GO Pathways"))
dev.off()

# 8. Additional Pathway Enrichment: KEGG
# ------------------------------------------------------------------------------------------
message("--> Preparing for KEGG GSEA...")
# Map Ensembl to Entrez ID for KEGG
entrez_list <- mapIds(org.Hs.eg.db,
  keys = names(gene_list),
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Remove genes without Entrez ID mapping
valid_genes <- !is.na(entrez_list)
gene_list_entrez <- gene_list[valid_genes]
names(gene_list_entrez) <- entrez_list[valid_genes]

# Resolve multiple Ensembl IDs mapping to the same Entrez ID by keeping max absolute log2FoldChange
entrez_df <- data.frame(entrez = names(gene_list_entrez), fc = as.numeric(gene_list_entrez))
entrez_df <- entrez_df %>%
  group_by(entrez) %>%
  slice_max(order_by = abs(fc), n = 1, with_ties = FALSE) %>%
  ungroup()

gene_list_entrez <- entrez_df$fc
names(gene_list_entrez) <- entrez_df$entrez

# Ensure it remains a sorted numeric vector
gene_list_entrez <- sort(gene_list_entrez, decreasing = TRUE)

message("--> Running GSEA for KEGG Pathways...")
gse_kegg <- gseKEGG(
  geneList = gene_list_entrez,
  organism = "hsa",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05,
  eps = 0,
  nPermSimple = 10000,
  verbose = FALSE
)

# Convert Entrez IDs to Gene Symbols in the results for readability
gse_kegg <- setReadable(gse_kegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")

# Save KEGG results
write.csv(as.data.frame(gse_kegg), file = paste0("results/", PROJECT_ID, "_KEGG_GSEA_Results.csv"))

# Focus specifically on target pathways for KEGG
target_pathways_kegg <- gse_kegg@result %>% filter(grepl(TARGET_PATHWAY_KEYWORD, Description, ignore.case = TRUE))
message("--> Identified Target KEGG Pathways matching '", TARGET_PATHWAY_KEYWORD, "':")
print(target_pathways_kegg[, c("ID", "Description", "NES", "p.adjust")])

if (nrow(target_pathways_kegg) > 0) {
  # Create a clean filename replacing special symbols in your keyword
  safe_pw_name <- gsub("\\|", "_", TARGET_PATHWAY_KEYWORD)
  write.csv(target_pathways_kegg, file = paste0("results/", PROJECT_ID, "_", safe_pw_name, "_KEGG_Pathway_Results.csv"), row.names = FALSE)
} else {
  message("--> Notice: No statistically significant KEGG pathways matching '", TARGET_PATHWAY_KEYWORD, "' were enriched in this comparison.")
}

# Generate KEGG GSEA Dotplot
message("--> Generating KEGG GSEA Dotplot...")
pdf(paste0("plots/", PROJECT_ID, "_KEGG_GSEA_Dotplot.pdf"), width = 10, height = 8)
print(dotplot(gse_kegg, showCategory = 15, title = "Top Enriched KEGG Pathways"))
dev.off()

message("==========================================================================================")
message("--> Analysis complete! Check the 'results' and 'plots' directories for output files.")
message("==========================================================================================")
