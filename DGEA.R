# Load libraries
library(DESeq2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggplot2)
library(EnhancedVolcano)
library(pheatmap)



# Import the count matrix
# Rows = genes
# Columns = sample barcodes
# Values = UMI-deduplicated counts
# read.delim() reads a tab-separated text file
# row.names = 1 tells R to use the first column of the file as row names
# By default, R may change column names to make them syntactically valid
# check.names = FALSE tells R to keep the original column names exactly as
# they appear in the file
counts <- read.delim(
  "~/Desktop/Omics_in_practice/RNAseq/Count_matrices/umi_counts.txt",
  row.names = 1,       
  check.names = FALSE  
)



# Inspect the first six rows of the count matrix
head(counts)
View(counts)



# Import the barcode-to-sample mapping
# This file contains two columns:
# Barcode = the unique DNA barcode assigned to each sample
# Sample = the corresponding sample number (1–24)
# read.delim() reads a tab-separated text file
samples <- read.delim("~/Desktop/Omics_in_practice/RNAseq/Sample_barcodes/barcode_samples.tsv")

# Inspect the first six barcode–sample number pairs
head(samples)



# Match the sample barcodes to their sample numbers
# match() takes each barcode from colnames(counts) (the column names in counts)
# and looks for it in samples$Barcode
# It returns the row number where each barcode was found in samples
# For example, if the first barcode (first column name) was found in row 3
# and the second barcode (second column name) in row 5,
# idx will contain 3, 5, etc.
idx <- match(colnames(counts), samples$Barcode)



# Check that all barcodes were found
# match() returns NA if a barcode was not found
# anyNA(idx) returns TRUE if there is at least one NA in idx
# ! reverses TRUE to FALSE and FALSE to TRUE
# So if there is at least one NA, !anyNA(idx) returns FALSE
# stopifnot() stops the code if the result is FALSE (if any barcode was not found)
stopifnot(!anyNA(idx))



# Retrieve the sample numbers corresponding to each barcode
# samples$Sample[idx] selects the values from the Sample column in samples
# using the row numbers stored in idx
# For example, if idx contains 3, 5, it retrieves the sample numbers from rows 3 and 5
# These sample numbers are in the same order as the barcodes in counts
# as.integer() converts the sample numbers into integers
sample_numbers <- as.integer(samples$Sample[idx])



# Replace barcode column names with sample names
# paste0() combines "Sample_" with each sample number separately
# For example, sample numbers 2 and 7 become Sample_2 and Sample_7
colnames(counts) <- paste0("Sample_", sample_numbers)



# Reorder the count matrix columns from Sample_1 to Sample_24
# paste0("Sample_", 1:24) generates Sample_1, Sample_2, ..., Sample_24
# counts[, ...] selects all rows and the columns specified after the comma
# The columns are rearranged in the order in which their names were passed to counts[]
# (so starting with Sample_1 and ending with Sample_24)
counts <- counts[, paste0("Sample_", 1:24)]
write.table(
  counts,
  file = "~/Desktop/Omics_in_practice/RNAseq/Count_matrices/umi_counts_sample_numbers.txt",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)



# Filter lowly expressed genes
# Keep genes with at least 10 UMIs in at least 2 samples
# counts >= 10 creates a TRUE/FALSE matrix
# TRUE means that a gene has at least 10 UMIs in that sample, FALSE means it doesn't
# rowSums() counts how many samples have at least 10 UMIs for each gene
# This works because TRUE = 1 and FALSE = 0
# >= 2 means that at least 2 samples must meet this condition

keep <- rowSums(counts >= 10) >= 2



# Keep only genes that passed the filtering threshold
# keep contains TRUE for genes that passed the filtering and FALSE for genes 
# that didn't
# counts[keep, ] selects only rows where keep is TRUE and all the columns
counts_filtered <- counts[keep, ]



# Inspect the filtered count matrix
dim(counts_filtered)



# Export the filtered count matrix
# write.table() saves counts_filtered as a text file
# file specifies where the file will be saved and what it will be called
# sep = "\t" separates the columns using tabs
# quote = FALSE prevents R from putting quotation marks around text values
# row.names = TRUE includes the row names (Ensembl IDs) as the first column in the exported file
# col.names = NA includes the column names (sample names) in the exported file and leaves
# the column name above the Ensembl IDs (first column) empty
write.table(
  counts_filtered,
  file = "~/Desktop/Omics_in_practice/RNAseq/Count_matrices/umi_counts_filtered.txt",
  sep = "\t",
  quote = FALSE,
  row.names = TRUE,
  col.names = NA
)



# Create the metadata table for DESeq2
# Retrieve sample names from the filtered count matrix
sample_names <- colnames(counts_filtered)



# Create an empty metadata table with sample names as row names
metadata <- data.frame(row.names = sample_names)



# Create a column for timepoints
# Specify the 8 timepoints
timepoints <- c("0h", "6h", "1d", "2d", "3d", "4d", "7d", "8d")

# rep() repeats the 8 timepoints 3 times (once for each replicate)
metadata$timepoint <- rep(timepoints, times = 3)



# Create a column for replicates
# rep() repeats each number (1, 2, and 3) 8 times
metadata$replicate <- rep(1:3, each = 8)



# Inspect the metadata table
View(metadata)



# Check that the column names of counts_filtered match the row names of metadata
# and that they are in the same order
all(colnames(counts_filtered) == rownames(metadata))



# Run DESeq2
dds <- DESeqDataSetFromMatrix(
  countData = counts_filtered, 
  colData = metadata,
  design = ~ timepoint
)

dds <- DESeq(dds)



# DESeq2 results
# 6 hours vs 0 hours
res_6h <- results(dds, contrast = c("timepoint", "6h", "0h"))
View(as.data.frame(res_6h))

# 1 day vs 0 hours
res_1d <- results(dds, contrast = c("timepoint", "1d", "0h"))
View(as.data.frame(res_1d))

# 4 days vs 0 hours
res_4d <- results(dds, contrast = c("timepoint", "4d", "0h"))
View(as.data.frame(res_4d))

# 8 days vs 0 hours
res_8d <- results(dds, contrast = c("timepoint", "8d", "0h"))
View(as.data.frame(res_8d))





# Add gene symbols to the DESeq2 result tables

# Retrieve Ensembl IDs from the row names of the DESeq2 dataset
# sub() removes the version suffixes from the Ensembl IDs
# Specifically, it removes the period and the numbers after it at the end of each ID
# So for example, ENSG00000141510.18 becomes ENSG00000141510
ensembl_ids <- sub("\\.[0-9]+$", "", rownames(dds))



# Map Ensembl IDs to gene symbols
# mapIds() creates a vector where the names are Ensembl IDs
# and the values are their corresponding gene symbols
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = ensembl_ids,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")

# The org.Hs.eg.db annotation package lets you convert between gene IDs
# (ENSEMBL, SYMBOL, ENTREZ, etc.) for human genes

# mapIds() arguments:
# org.Hs.eg.db: the annotation database for human genes; lets you convert between
# different gene IDs
# keys = ensembl_ids: your input IDs; here: Ensembl gene IDs without version suffixes
# column = "SYMBOL": what you want to get; here: gene symbols (e.g. TP53, MYC)
# keytype = "ENSEMBL": tells R what type your input IDs are (Ensembl IDs)
# multiVals = "first": if one Ensembl ID maps to multiple gene symbols, take the first symbol



# Replace missing gene symbols with their Ensembl IDs
# is.na(gene_symbols) checks each element in gene_symbols to see if it is NA
# It returns TRUE if the element is NA and FALSE if it isn't
# gene_symbols[is.na(gene_symbols)] selects the elements in gene_symbols
# where is.na(gene_symbols) is TRUE (so the elements that are NA)
# ensembl_ids[is.na(gene_symbols)] selects elements from the ensembl_ids vector
# using the same TRUE/FALSE values from is.na(gene_symbols)
# This means that it selects the Ensembl IDs at the same positions
# where gene_symbols contains NA
# For example, if the 2nd and 4th elements in gene_symbols are NA,
# it selects the 2nd and 4th Ensembl IDs from ensembl_ids
# These Ensembl IDs are then used to replace the NAs in gene_symbols
# The result is a gene_symbols vector that contains gene symbols where
# available and Ensembl IDs where the symbol was missing
gene_symbols[is.na(gene_symbols)] <- ensembl_ids[is.na(gene_symbols)]



# Add gene symbols as a column to the DESeq2 results tables
# unname() removes the Ensembl IDs stored as names in the gene_symbols vector
# The gene symbols are added in the same order as the genes in each results table
res_6h$gene_symbols <- unname(gene_symbols)
res_1d$gene_symbols <- unname(gene_symbols)
res_8d$gene_symbols <- unname(gene_symbols)



# Inspect the results
View(as.data.frame(res_6h))
View(as.data.frame(res_1d))
View(as.data.frame(res_8d))



# Apply variance-stabilizing transformation
# vst() applies variance-stabilizing transformation to the counts stored in dds
# The transformed data is saved as vsd
# blind = FALSE uses the design formula in dds when estimating the dispersion trend
vsd <- vst(dds, blind = FALSE)



# Perform PCA
# plotPCA() performs PCA on the VST-transformed counts
# By default, it uses the 500 genes with the highest variation across samples
# intgroup tells R which information from metadata to add to pcaData
# pcaData contains the PC1 and PC2 values of each sample, as well as sample names
# Here, we also add the timepoint and replicate of each sample
# We can then use this information to give samples different colors
# depending on their timepoint and different shapes depending on their replicate
# returnData = TRUE returns the data used to make the PCA plot instead of the plot itself
# (that way, I can make the plot using ggplot)
pcaData <- plotPCA(
  vsd,
  intgroup = c("timepoint", "replicate"),
  returnData = TRUE
)



# Calculate the percentage of variance explained by each principal component
# attr(pcaData, "percentVar") retrieves the proportion of variance explained
# by PC1 and PC2 (as a fraction, for example, 0.45)
# Multiplying by 100 converts these proportions into percentages
# round() rounds the percentages to whole numbers
percentVar <- round(100 * attr(pcaData, "percentVar"))



# Arrange timepoints in chronological order
# factor() converts timepoints into categories
# levels = timepoints sets their order to 0h, 6h, 1d, 2d, 3d, 4d, 7d, 8d
# This ensures they appear in this order in the legend
pcaData$timepoint <- factor(pcaData$timepoint, levels = timepoints)



# Plot the PCA
# ggplot() creates the plot using the data stored in pcaData
# aes() specifies which variables to use for the x and y axes, colors, and shapes
# The x axis shows PC1 and the y axis shows PC2
# Each point represents one sample
# color = timepoint assigns different colors to different timepoints
# shape = factor(replicate) assigns different shapes to different replicates
# factor() converts the replicate numbers (1, 2, 3) into categories
# geom_point(size = 3) displays each sample as a point of size 3
# xlab() and ylab() label the axes (PC1/PC2: ...% of variance explained)
# labs(shape = "Replicate") changes the title of the shape legend (otherwise
# it says factor(replicate))
# coord_fixed() ensures the x and y axes have the same scale
ggplot(pcaData, aes(x = PC1, y = PC2, color = timepoint, shape = factor(replicate))) +
  geom_point(size = 3) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  labs(shape = "Replicate") +
  coord_fixed()



# Volcano plot: 6 hours vs 0 hours
# EnhancedVolcano() creates a volcano plot using the DESeq2 results
# res_6h contains the results for 6h vs 0h
# lab = res_6h$gene_symbols uses gene symbols to label the genes
# x = "log2FoldChange" shows the log2 fold change on the x axis
# Negative values mean lower expression at 6h, positive values mean higher expression
# at 6h
# y = "padj" shows -log10 of the adjusted p-values on the y axis
# Genes with smaller adjusted p-values are higher on the plot
# pCutoff = 0.05 sets the adjusted p-value threshold at 0.05
# FCcutoff = 1 sets the log2 fold change threshold at 1 (2-fold change)
# Genes that pass both thresholds are highlighted
EnhancedVolcano(res_6h,
                lab = res_6h$gene_symbols,
                x = "log2FoldChange",
                y = "padj",
                title = "6 hours vs 0 hours",
                pCutoff = 0.05,
                FCcutoff = 1)




# Volcano plot: 4 hours vs 0 hours
res_4d <- results(dds, contrast = c("timepoint", "4d", "0h"))



# Add gene symbols
res_4d$gene_symbols <- unname(gene_symbols)



# Volcano plot: 4 days vs 0 hours
EnhancedVolcano(res_4d,
                lab = res_4d$gene_symbols,
                x = "log2FoldChange",
                y = "padj",
                title = "4 days vs 0 hours",
                pCutoff = 0.05,
                FCcutoff = 1)



# Heatmap: 6 hours vs 0 hours
# Select the 30 genes with the smallest adjusted p-values
# order() sorts the adjusted p-values in res_6h$padj in ascending order
# It returns the row positions of the sorted genes (not the actual adjusted p-values)
# The first position corresponds to the row position of the gene with the 
# smallest adjusted p-value
# na.last = NA excludes genes with missing adjusted p-values
# head(..., 30) selects the first 30 positions (the 30 genes with the smallest adjusted p-values)
top_genes <- head(order(res_6h$padj, na.last = NA), 30)



# Find E4F1 and ESRRA
# match() looks for E4F1 and ESRRA in res_6h$gene_symbols
# It returns their row positions in res_6h
genes_of_interest <- match(c("E4F1", "ESRRA"), res_6h$gene_symbols)



# Combine the top 30 genes with E4F1 and ESRRA
# c() combines their row positions into one vector
# unique() removes duplicates if E4F1 or ESRRA is already among the top 30
# So selected_genes now contains the row positions of the 30 genes with the
# smallest adjusted p-values, plus the row positions of E4F1 and ESRRA
selected_genes <- unique(c(top_genes, genes_of_interest))



# Select the three replicates at 0h and 6h
# Sample_1, Sample_9, and Sample_17 are the 0h samples
# Sample_2, Sample_10, and Sample_18 are the 6h samples
# paste0() adds "Sample_" before each number
# So selected_samples contains: "Sample_1" "Sample_9" "Sample_17" "Sample_2"  
# "Sample_10" "Sample_18"
selected_samples <- paste0("Sample_", c(1, 9, 17, 2, 10, 18))



# Extract VST-transformed expression values
# assay(vsd) retrieves the VST-transformed count matrix (that I created earlier
# for PCA)
# [selected_genes, selected_samples] selects specific rows and columns
# selected_genes specifies the rows (the row positions of the 30 genes with the
# smallest adjusted p-values + the row positions of E4F1 and ESRRA)
# selected_samples specifies the columns (the six samples at 0h and 6h,
# with 3 replicates per timepoint)
# So heatmap_mat contains the VST-transformed expression values of the selected
# genes (rows) in the six selected samples (columns)
heatmap_mat <- assay(vsd)[selected_genes, selected_samples]



# Replace Ensembl IDs with gene symbols for display
# Otherwise, the heatmap would show Ensembl IDs instead of gene symbols
# res_6h$gene_symbols[selected_genes] retrieves the gene symbols from res_6h
# at the row positions stored in selected_genes
# rownames(heatmap_mat) <- replaces the row names of heatmap_mat with these gene symbols
rownames(heatmap_mat) <- res_6h$gene_symbols[selected_genes]



# Retrieve sample information from metadata
# In metadata, sample names are row names
# [selected_samples, ...] selects the rows of our six samples
# c("timepoint", "replicate") selects only these two columns
# So annotation_col contains sample names as row names and timepoint and replicate as columns
annotation_col <- metadata[selected_samples, c("timepoint", "replicate")]



# factor() converts the replicate numbers (1, 2, 3) into categories
# This allows pheatmap() to show the different replicates as separate groups
annotation_col$replicate <- factor(annotation_col$replicate)



# Generate the heatmap
# pheatmap() creates a heatmap using the VST-transformed expression values
# scale = "row" scales each gene separately so that its mean is 0
# and its standard deviation is 1
# This makes it easier to compare expression patterns between genes
# annotation_col adds the timepoint and replicate information above the heatmap
# cluster_cols = FALSE keeps the samples in the selected order (1, 9, 17, 2, 10, 18)
# main sets the title of the heatmap
pheatmap(
  heatmap_mat,
  scale = "row",
  annotation_col = annotation_col,
  cluster_cols = FALSE,
  main = "6h vs 0h"
)



# Heatmap: 4 days vs 0 hours
# Select the 30 genes with the smallest adjusted p-values
# order() sorts the adjusted p-values in res_4d$padj in ascending order
# It returns the row positions of the sorted genes (not the actual adjusted p-values)
# The first position corresponds to the row position of the gene with the
# smallest adjusted p-value
# na.last = NA excludes genes with missing adjusted p-values
# head(..., 30) selects the first 30 positions (the 30 genes with the smallest adjusted p-values)
top_genes <- head(order(res_4d$padj, na.last = NA), 30)



# Find E4F1
# match() looks for E4F1 in res_4d$gene_symbols
# It returns its row position in res_4d
gene_of_interest <- match("E4F1", res_4d$gene_symbols)



# Combine the top 30 genes with E4F1
# c() combines their row positions into one vector
# unique() removes duplicates if E4F1 is already among the top 30
# So selected_genes now contains the row positions of the 30 genes with the
# smallest adjusted p-values, plus the row position of E4F1
selected_genes <- unique(c(top_genes, gene_of_interest))



# Select the three replicates at 0h and 4d
# Sample_1, Sample_9, and Sample_17 are the 0h samples
# Sample_6, Sample_14, and Sample_22 are the 4d samples
# paste0() adds "Sample_" before each number
# So selected_samples contains: "Sample_1" "Sample_9" "Sample_17" "Sample_6"
# "Sample_14" "Sample_22"
selected_samples <- paste0("Sample_", c(1, 9, 17, 6, 14, 22))



# Extract VST-transformed expression values
# assay(vsd) retrieves the VST-transformed count matrix (that I created earlier
# for PCA)
# [selected_genes, selected_samples] selects specific rows and columns
# selected_genes specifies the rows (the row positions of the 30 genes with the
# smallest adjusted p-values + the row position of E4F1)
# selected_samples specifies the columns (the six samples at 0h and 4d,
# with 3 replicates per timepoint)
# So heatmap_mat contains the VST-transformed expression values of the selected
# genes (rows) in the six selected samples (columns)
heatmap_mat <- assay(vsd)[selected_genes, selected_samples]



# Replace Ensembl IDs with gene symbols for display
# Otherwise, the heatmap would show Ensembl IDs instead of gene symbols
# res_4d$gene_symbols[selected_genes] retrieves the gene symbols from res_4d
# at the row positions stored in selected_genes
# rownames(heatmap_mat) <- replaces the row names of heatmap_mat with these gene symbols
rownames(heatmap_mat) <- res_4d$gene_symbols[selected_genes]



# Retrieve sample information from metadata
# In metadata, sample names are row names
# [selected_samples, ...] selects the rows of our six samples
# c("timepoint", "replicate") selects only these two columns
# So annotation_col contains sample names as row names and timepoint and replicate as columns
annotation_col <- metadata[selected_samples, c("timepoint", "replicate")]



# factor() converts the replicate numbers (1, 2, 3) into categories
# This allows pheatmap() to show the different replicates as separate groups
annotation_col$replicate <- factor(annotation_col$replicate)



# Generate the heatmap
# pheatmap() creates a heatmap using the VST-transformed expression values
# scale = "row" scales each gene separately so that its mean is 0
# and its standard deviation is 1
# This makes it easier to compare expression patterns between genes
# annotation_col adds the timepoint and replicate information above the heatmap
# cluster_cols = FALSE keeps the samples in the selected order (1, 9, 17, 6, 14, 22)
# main sets the title of the heatmap
pheatmap(
  heatmap_mat,
  scale = "row",
  annotation_col = annotation_col,
  cluster_cols = FALSE,
  main = "4d vs 0h"
)


# Count significantly upregulated genes at 4d
# padj < 0.05 selects genes with significant adjusted p-values
# log2FoldChange > 1 selects genes with more than a 2-fold increase
# sum() counts how many genes meet both conditions
upregulated <- sum(res_4d$padj < 0.05 &
                     res_4d$log2FoldChange > 1, na.rm = TRUE)

# Count significantly downregulated genes at 4d
# log2FoldChange < -1 selects genes with more than a 2-fold decrease
downregulated <- sum(res_4d$padj < 0.05 &
                       res_4d$log2FoldChange < -1, na.rm = TRUE)

# Calculate the total number of DEGs
total_DEGs <- upregulated + downregulated

# Display the results
upregulated
downregulated
total_DEGs
