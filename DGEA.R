# Import the count matrix
# Each row represents a gene 
# Each column represents a sample barcode
# The values represent reads (UMI-deduplicated)

counts <- read.delim(
  "~/Desktop/Omics_in_practice/umi_counts.txt",
  row.names = 1,       # Use the first column (Ensembl gene IDs) as row names
  check.names = FALSE  # Preserve the original barcode sequences as column names
)

# Inspect the first six rows of the count matrix
head(counts)
View(counts)



# Import the barcode-to-sample mapping
# This file contains two columns:
# Barcode = the unique DNA barcode assigned to each sample
# Sample = the corresponding sample number (1–24)

samples <- read.delim("~/Desktop/Omics_in_practice/barcode_samples.tsv")

# Inspect the first six barcode–sample number pairs
head(samples)



# Match the sample barcodes to their sample numbers
# match() finds each barcode from colnames(counts) in samples$Barcode
# It returns the position (row number) of each barcode in samples
# This allows us to assign the correct sample number to each barcode,
# even if the barcodes are in a different order in the two files
idx <- match(colnames(counts), samples$Barcode)

# Check that all barcodes were found
# match() returns NA if a barcode from counts was not found in samples$Barcode
# anyNA(idx) checks whether idx contains any NA values
# stopifnot() stops the code if any barcode could not be matched
stopifnot(!anyNA(idx))

# Retrieve the sample numbers corresponding to each barcode
# samples$Sample[idx] retrieves the sample numbers using the row positions in idx
# This gives us the sample numbers in the same order as the count matrix columns
# as.integer() converts the sample numbers into integers
sample_numbers <- as.integer(samples$Sample[idx])

# Replace barcode column names with Sample_1, Sample_2, etc.
colnames(counts) <- paste0("Sample_", sample_numbers)



# Reorder the count matrix columns from Sample_1 to Sample_24
counts <- counts[, paste0("Sample_", 1:24)]


# Filter lowly expressed genes
# Keep genes with at least 10 reads in at least 2 samples.
# counts >= 10 creates a TRUE/FALSE matrix.
# rowSums() counts how many samples meet this threshold for each gene.

keep <- rowSums(counts >= 10) >= 2

# Retain only genes that pass the filtering threshold
counts <- counts[keep, , drop = FALSE]

# Save the filtered matrix with original Ensembl IDs (will use it for DESeq2)
counts_filtered <- counts

# Inspect the filtered count matrix
dim(counts_filtered)



# Export the filtered matrix
write.table(
  counts,
  file = "~/Desktop/Omics_in_practice/umi_counts_filtered.txt",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)



# Create the metadata table for DESeq2
# Retrieve sample names from the count matrix
samples <- colnames(counts)

# Create an empty metadata table with sample names as row names
metadata <- data.frame(row.names = samples)



# 2. Extract sample numbers
# sub() removes "Sample_" from each sample name.
# as.integer() converts the remaining text into numbers.
# For example, "Sample_12" becomes 12.

sample_numbers <- as.integer(sub("Sample_", "", samples))

# Verify that all 24 expected samples are present exactly once
stopifnot(
  length(sample_numbers) == 24,
  setequal(sample_numbers, 1:24),
  !anyDuplicated(sample_numbers)
)



# Create a column for timepoints
# Define the 8 experimental timepoints
timepoints <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

# Assign each sample to its corresponding timepoint
# %% calculates the remainder after division by 8.
# This gives the position of each sample within its group of 8.

metadata$timepoint <- factor(
  timepoints[((sample_numbers - 1) %% 8) + 1],
  levels = timepoints
)

# factor() converts timepoints into categorical variables.
# levels = timepoints preserves their chronological order.
# The first level ("0h") will be the reference for DESeq2.



# Create a column for replicates
# %/% performs integer division (division without the remainder).
# Samples 1-8 belong to replicate 1.
# Samples 9-16 belong to replicate 2.
# Samples 17-24 belong to replicate 3.

metadata$replicate <- factor(((sample_numbers - 1) %/% 8) + 1)



# Inspect the metadata table
head(metadata)
View(metadata)



# Check that sample names match between the count matrix and metadata
all(colnames(counts) == rownames(metadata))



# Run DESeq2
library(DESeq2)

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ timepoint
)

dds <- DESeq(dds)



# DESeq2 results
# 6 hours vs 0 hours
res_6h <- results(dds, contrast = c("timepoint", "6h", "0h"))
res_6h

# 1 day vs 0 hours
res_1d <- results(dds, contrast = c("timepoint", "1d", "0h"))

# 8 days vs 0 hours
res_8d <- results(dds, contrast = c("timepoint", "8d", "0h"))
View(counts)



# Add gene symbols to the DESeq2 results tables

library(org.Hs.eg.db)
library(AnnotationDbi)

# Remove version suffixes from Ensembl IDs
ensembl_ids <- sub("\\.[0-9]+$", "", rownames(dds))

# Start with the original identifiers
# Existing gene symbols will remain unchanged
gene_names <- ensembl_ids

# Identify which entries are Ensembl gene IDs
is_ensembl <- grepl("^ENSG[0-9]+$", ensembl_ids)

# Keep only Ensembl IDs recognized by org.Hs.eg.db
valid_ids <- intersect(
  unique(ensembl_ids[is_ensembl]),
  keys(org.Hs.eg.db, keytype = "ENSEMBL")
)

# Map valid Ensembl IDs to gene symbols
if (length(valid_ids) > 0) {
  
  mapped_names <- mapIds(org.Hs.eg.db,
                         keys = valid_ids,
                         column = "SYMBOL",
                         keytype = "ENSEMBL",
                         multiVals = "first")
  
  # Replace successfully mapped Ensembl IDs with gene symbols
  idx <- match(ensembl_ids, names(mapped_names))
  has_symbol <- !is.na(idx) & !is.na(mapped_names[idx])
  
  gene_names[has_symbol] <- unname(mapped_names[idx[has_symbol]])
}

# Add gene symbols as a new column to each results table
res_6h$gene_symbols <- gene_names
res_1d$gene_symbols <- gene_names
res_8d$gene_symbols <- gene_names

# Inspect the annotated results
View(as.data.frame(res_6h))
View(as.data.frame(res_1d))
View(as.data.frame(res_8d))




library(ggplot2)

# Apply variance-stabilizing transformation
vsd <- vst(dds, blind = FALSE)

# vst() applies variance-stabilizing transformation to the count matrix stored in dds
# and saves the transformed object as vsd
# blind = FALSE uses the design formula to estimate the dispersion trend
# This is appropriate when samples are expected to differ strongly by condition



# Extract the VST-transformed count matrix
mat <- assay(vsd)



# Perform PCA
pcaData <- plotPCA(
  vsd,
  intgroup = c("timepoint", "replicate"),
  returnData = TRUE
)

# plotPCA() performs PCA on the VST-transformed counts
# intgroup specifies which metadata columns to include in pcaData
# Here, samples will be grouped by timepoint (color) and replicate (shape)
# returnData = TRUE returns the data used to make the PCA plot



# Calculate the percentage of variance explained
percentVar <- round(100 * attr(pcaData, "percentVar"))

# percentVar contains the proportion of variance explained by each PC
# Multiplying by 100 converts these proportions into percentages
# round() rounds the percentages to whole numbers



# Plot the PCA
ggplot(pcaData, aes(x = PC1, y = PC2, color = timepoint, shape = replicate)) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed()

# Each point represents one sample
# Color represents the experimental timepoint
# Shape represents the biological replicate
# PC1 and PC2 represent the two principal components explaining the most variance
# coord_fixed() ensures equal scaling of the x and y axes




# Volcano plot: 6 hours vs 0 hours
library(EnhancedVolcano)

EnhancedVolcano(res_6h,
                lab = res_6h$gene_symbols,
                x = "log2FoldChange",
                y = "padj",
                title = "6 hours vs 0 hours",
                pCutoff = 0.05,
                FCcutoff = 1)




# Heat map: 6 hours vs 0 hours
library(pheatmap)

# Retrieve the DESeq2 results
res <- as.data.frame(res_6h)

# Retrieve gene symbols from the results table
gene_symbols <- as.character(res$gene_symbols)

# Retrieve Ensembl IDs without version suffixes
ensembl_ids <- sub("\\.[0-9]+$", "", rownames(res))

# Explicitly identify E4F1 and ESRRA
# This also works if their gene symbol annotation was missing
gene_symbols[ensembl_ids == "ENSG00000167967" |
               gene_symbols == "E4F"] <- "E4F1"

gene_symbols[ensembl_ids == "ENSG00000173153"] <- "ESRRA"

# Replace missing gene symbols with their Ensembl IDs
gene_symbols[is.na(gene_symbols) | gene_symbols == ""] <-
  ensembl_ids[is.na(gene_symbols) | gene_symbols == ""]



# Select the top 30 differentially expressed genes
# Order genes by adjusted p-value (smallest first)
top_genes <- head(
  rownames(res)[order(res$padj, na.last = NA)],
  30
)



# Include E4F1 and ESRRA
genes_of_interest <- c("E4F1", "ESRRA")

# Check whether both genes are present
missing_genes <- setdiff(genes_of_interest, gene_symbols)

if (length(missing_genes) > 0) {
  stop("Genes not found: ", paste(missing_genes, collapse = ", "))
}

# Retrieve their corresponding row names (Ensembl IDs)
interest_ids <- rownames(res)[gene_symbols %in% genes_of_interest]

# Combine the top 30 genes with E4F1 and ESRRA
# unique() prevents duplicates
selected_genes <- unique(c(top_genes, interest_ids))



# Select only the 0h and 6h samples
sample_info <- as.data.frame(colData(dds))

selected_samples <- rownames(sample_info)[
  sample_info$timepoint %in% c("0h", "6h")
]

# Order samples by timepoint and replicate
selected_samples <- selected_samples[
  order(
    sample_info[selected_samples, "timepoint"],
    sample_info[selected_samples, "replicate"]
  )
]



# Extract VST-transformed expression values
heatmap_mat <- assay(vsd)[
  selected_genes,
  selected_samples,
  drop = FALSE
]

# Replace Ensembl IDs with gene symbols for display
rownames(heatmap_mat) <- make.unique(
  gene_symbols[match(selected_genes, rownames(res))]
)



# Create sample annotations
annotation_col <- sample_info[
  selected_samples,
  c("timepoint", "replicate"),
  drop = FALSE
]

# Remove unused timepoint levels from the annotation
annotation_col$timepoint <- droplevels(annotation_col$timepoint)



# Generate the heatmap
pheatmap(
  heatmap_mat,
  scale = "row",
  annotation_col = annotation_col,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 8,
  main = "Differential gene expression: 6h vs 0h"
)