# Import the original BRB-seq UMI count matrix
counts <- read.delim(
  "~/Desktop/Omics_in_practice/RNAseq/Count_matrices/umi_counts_sample_numbers.txt",
  row.names = 1,
  check.names = FALSE
)

# Check the dimensions of the count matrix
dim(counts)

# Preview the first six genes and first five samples
head(counts[, 1:5])

# Select the three biological replicates from the 0h timepoint
samples_0h <- c("Sample_1", "Sample_9", "Sample_17")

# Extract their UMI counts from the original count matrix
counts_0h <- counts[, samples_0h, drop = FALSE]

# Check the dimensions
dim(counts_0h)

# Preview the first six genes
head(counts_0h)

# Calculate the total number of UMIs in each sample
colSums(counts_0h)

# Import the gene-length annotation
gene_lengths <- read.delim(
  "~/Desktop/Omics_in_practice/ChIPseq/Results/gencode_v50_gene_lengths.tsv",
  header = FALSE,
  col.names = c("Gene", "Length_bp")
)

# Check the dimensions
dim(gene_lengths)

# Preview the first six genes
head(gene_lengths)

# Check whether any gene lengths are missing
sum(is.na(gene_lengths$Length_bp))

# Check whether any genes have a length of zero
sum(gene_lengths$Length_bp == 0)

# Remove version numbers from the RNA-seq Ensembl gene IDs
gene_ids <- sub("\\.[0-9]+$", "", rownames(counts_0h))

# Preview the cleaned gene IDs
head(gene_ids)

# Find the corresponding row in the gene-length annotation
idx <- match(gene_ids, gene_lengths$Gene)

# Count how many RNA-seq genes have matching gene lengths
sum(!is.na(idx))

# Count how many RNA-seq genes have no matching gene length
sum(is.na(idx))

# Check for duplicate gene IDs after removing version numbers
sum(duplicated(gene_ids))

# Identify genes without a matching gene length
unmatched <- is.na(idx)

# Check how many unmatched genes have at least one UMI count
sum(rowSums(counts_0h[unmatched, , drop = FALSE]) > 0)

# Calculate the total UMI counts belonging to unmatched genes
# Separately for each of the three samples
colSums(counts_0h[unmatched, , drop = FALSE])

# Inspect the first ten unmatched gene IDs
head(gene_ids[unmatched], 10)

# Keep only genes with a matching gene length
counts_matched <- counts_0h[!unmatched, , drop = FALSE]

# Replace versioned Ensembl IDs with IDs without version numbers
rownames(counts_matched) <- gene_ids[!unmatched]

# Extract the corresponding gene lengths
# idx ensures the lengths follow the same order as the count matrix
lengths_bp <- gene_lengths$Length_bp[idx[!unmatched]]

# Check the dimensions
dim(counts_matched)

# Preview the first six genes and their UMI counts
head(counts_matched)

# Preview the corresponding gene lengths
head(lengths_bp)

# Confirm that every retained gene has a valid length
stopifnot(
  length(lengths_bp) == nrow(counts_matched),
  !anyNA(lengths_bp),
  all(lengths_bp > 0)
)

# Convert gene lengths from base pairs to kilobases
lengths_kb <- lengths_bp / 1000

# Divide each gene's UMI counts by its length in kilobases
# sweep() applies the corresponding gene length to each row
counts_per_kb <- sweep(
  as.matrix(counts_matched),
  1,
  lengths_kb,
  "/"
)

# Calculate the sum of length-adjusted counts in each sample
total_counts_per_kb <- colSums(counts_per_kb)

# Calculate TPM separately for each sample
# Each gene's length-adjusted count is divided by its sample total
# and multiplied by 1,000,000
tpm <- sweep(
  counts_per_kb,
  2,
  total_counts_per_kb,
  "/"
) * 1e6

# Check the dimensions
dim(tpm)

# Verify that TPM sums to approximately 1,000,000 per sample
colSums(tpm)

# Preview TPM values for the first six genes with detected counts
head(tpm[rowSums(counts_matched) > 0, , drop = FALSE])

# Calculate the mean TPM across the three 0h replicates
# rowMeans() calculates the average across columns for each gene
mean_tpm <- rowMeans(tpm)

# Create a table containing each Ensembl gene ID and its mean TPM
expression <- data.frame(
  Gene = rownames(tpm),
  TPM = mean_tpm,
  row.names = NULL
)

# Check the dimensions
dim(expression)

# Preview the first six genes
head(expression)

# Check how many genes have a mean TPM greater than zero
sum(expression$TPM > 0)

# Check for missing expression values
sum(is.na(expression$TPM))

# Export the mean TPM values to a tab-separated file
write.table(
  expression,
  file = "~/Desktop/Omics_in_practice/ChIPseq/Results/expression.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Import the exported file to verify that it was saved correctly
expression_check <- read.delim(
  "~/Desktop/Omics_in_practice/ChIPseq/Results/expression.tsv"
)

# Check the dimensions and first six rows
dim(expression_check)
head(expression_check)

# Verify that the exported values match the original data
all.equal(expression, expression_check)

# Set the folder containing our integration files
integration_dir <- "~/Desktop/Omics_in_practice/ChIPseq/Results"

# Import the RNA-seq expression table
expr <- read.delim(
  file.path(integration_dir, "expression.tsv")
)

# Import the E4F1 gene scores
tf <- read.delim(
  file.path(integration_dir, "E4F1_gene_scores_ensembl.tsv"),
  header = FALSE,
  col.names = c("Gene", "TF")
)

# Import the H3K27ac gene scores
k27ac <- read.delim(
  file.path(integration_dir, "H3K27ac_gene_scores_ensembl.tsv"),
  header = FALSE,
  col.names = c("Gene", "H3K27ac")
)

# Import the H3K4me3 gene scores
k4me3 <- read.delim(
  file.path(integration_dir, "H3K4me3_gene_scores_ensembl.tsv"),
  header = FALSE,
  col.names = c("Gene", "H3K4me3")
)

# Import the H3K27me3 gene scores
k27me3 <- read.delim(
  file.path(integration_dir, "H3K27me3_gene_scores_ensembl.tsv"),
  header = FALSE,
  col.names = c("Gene", "H3K27me3")
)

# Check the dimensions of all five tables
dim(expr)
dim(tf)
dim(k27ac)
dim(k4me3)
dim(k27me3)

# Preview the E4F1 gene-score table
head(tf)

# Load dplyr for joining data frames
library(dplyr)

# Combine RNA-seq expression values with ChIP-seq gene scores
# Genes are matched using their Ensembl gene IDs
data <- expr %>%
  left_join(tf, by = "Gene") %>%
  left_join(k27ac, by = "Gene") %>%
  left_join(k4me3, by = "Gene") %>%
  left_join(k27me3, by = "Gene")

# Check the dimensions of the integrated table
dim(data)

# Preview the first six genes
head(data)

# Check how many missing values each column contains
colSums(is.na(data))

# Verify that each gene appears only once
sum(duplicated(data$Gene))

# Identify the four ChIP-seq score columns
chip_columns <- c("TF", "H3K27ac", "H3K4me3", "H3K27me3")

# Replace missing ChIP-seq scores with zero
# Genes without a detected promoter-overlapping peak receive a score of 0
for (col in chip_columns) {
  data[[col]][is.na(data[[col]])] <- 0
}

# Check that no missing values remain
colSums(is.na(data))

# Preview the first six genes
head(data)

# Count genes with a nonzero score for each ChIP-seq target
colSums(data[chip_columns] > 0)

# Log-transform the mean TPM values
# Adding 1 allows us to include genes with TPM = 0
data$logExpr <- log2(data$TPM + 1)

# Check the dimensions of the updated table
dim(data)

# Preview the first six genes
head(data)

# Summarize the distribution of log-transformed expression
summary(data$logExpr)

# Check that all transformed values are finite
all(is.finite(data$logExpr))



# Load ggplot2 for data visualization
library(ggplot2)

# Create a scatterplot of E4F1 promoter binding vs gene expression
p_tf <- ggplot(data, aes(x = TF, y = logExpr)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "lm", color = "red") +
  labs(
    title = "E4F1 promoter binding vs gene expression",
    x = "Maximum E4F1 promoter peak signal",
    y = "log2(mean TPM + 1)"
  ) +
  theme_bw()

# Display the plot
print(p_tf)

# Save the plot
ggsave(
  filename = file.path(integration_dir, "E4F1_vs_expression.png"),
  plot = p_tf,
  width = 7,
  height = 5,
  dpi = 300
)

# Calculate the Spearman correlation between E4F1 promoter signal
# and log-transformed gene expression
cor_tf <- cor.test(
  data$TF,
  data$logExpr,
  method = "spearman",
  exact = FALSE
)

# Display the correlation results
cor_tf



# Create a scatterplot of H3K27ac promoter signal vs gene expression
p_k27ac <- ggplot(data, aes(x = H3K27ac, y = logExpr)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "lm", color = "red") +
  labs(
    title = "H3K27ac promoter signal vs gene expression",
    x = "Maximum H3K27ac promoter peak signal",
    y = "log2(mean TPM + 1)"
  ) +
  theme_bw()

# Display the plot
print(p_k27ac)

# Save the plot
ggsave(
  filename = file.path(integration_dir, "H3K27ac_vs_expression.png"),
  plot = p_k27ac,
  width = 7,
  height = 5,
  dpi = 300
)

# Calculate the Spearman correlation between H3K27ac promoter signal
# and log-transformed gene expression
cor_k27ac <- cor.test(
  data$H3K27ac,
  data$logExpr,
  method = "spearman",
  exact = FALSE
)

# Display the correlation results
cor_k27ac



# Create a scatterplot of H3K4me3 promoter signal vs gene expression
p_k4me3 <- ggplot(data, aes(x = H3K4me3, y = logExpr)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "lm", color = "red") +
  labs(
    title = "H3K4me3 promoter signal vs gene expression",
    x = "Maximum H3K4me3 promoter peak signal",
    y = "log2(mean TPM + 1)"
  ) +
  theme_bw()

# Display the plot
print(p_k4me3)

# Save the plot
ggsave(
  filename = file.path(integration_dir, "H3K4me3_vs_expression.png"),
  plot = p_k4me3,
  width = 7,
  height = 5,
  dpi = 300
)

# Calculate the Spearman correlation between H3K4me3 promoter signal
# and log-transformed gene expression
cor_k4me3 <- cor.test(
  data$H3K4me3,
  data$logExpr,
  method = "spearman",
  exact = FALSE
)

# Display the correlation results
cor_k4me3



# Create a scatterplot of H3K27me3 promoter signal vs gene expression
p_k27me3 <- ggplot(data, aes(x = H3K27me3, y = logExpr)) +
  geom_point(alpha = 0.1, size = 0.5) +
  geom_smooth(method = "lm", color = "red") +
  labs(
    title = "H3K27me3 promoter signal vs gene expression",
    x = "Maximum H3K27me3 promoter peak signal",
    y = "log2(mean TPM + 1)"
  ) +
  theme_bw()

# Display the plot
print(p_k27me3)

# Save the plot
ggsave(
  filename = file.path(integration_dir, "H3K27me3_vs_expression.png"),
  plot = p_k27me3,
  width = 7,
  height = 5,
  dpi = 300
)

# Calculate the Spearman correlation between H3K27me3 promoter signal
# and log-transformed gene expression
cor_k27me3 <- cor.test(
  data$H3K27me3,
  data$logExpr,
  method = "spearman",
  exact = FALSE
)

# Display the correlation results
cor_k27me3



# Load the package for visualizing correlation matrices
library(corrplot)

# Select gene expression and the four ChIP-seq score columns
mat <- data %>%
  select(logExpr, TF, H3K27ac, H3K4me3, H3K27me3)

# Calculate Spearman correlations between all pairs of variables
cm <- cor(mat, method = "spearman")

# Display the correlation matrix
round(cm, 3)

# Rename variables for the heatmap
colnames(cm)[colnames(cm) == "TF"] <- "E4F1"
rownames(cm)[rownames(cm) == "TF"] <- "E4F1"

colnames(cm)[colnames(cm) == "logExpr"] <- "Gene expression"
rownames(cm)[rownames(cm) == "logExpr"] <- "Gene expression"

# Create the correlation heatmap
corrplot(
  cm,
  method = "color",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45
)

# Save the correlation heatmap
png(
  filename = file.path(integration_dir, "Correlation_heatmap.png"),
  width = 1800,
  height = 1600,
  res = 300
)

corrplot(
  cm,
  method = "color",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45
)

dev.off()



# Fit a multiple linear regression model
# Gene expression is the outcome variable
# E4F1 and the three histone modifications are predictors
model <- lm(
  logExpr ~ TF + H3K27ac + H3K4me3 + H3K27me3,
  data = data
)

# Display the regression results
summary(model)



# Save the multiple regression results to a text file
writeLines(
  capture.output(summary(model)),
  file.path(integration_dir, "Multiple_regression_results.txt")
)

# Export the corrected integrated RNA-seq and ChIP-seq table
write.table(
  data,
  file = file.path(integration_dir, "Integrated_table.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Verify that both files were saved
file.exists(file.path(integration_dir, "Multiple_regression_results.txt"))
file.exists(file.path(integration_dir, "Integrated_table.tsv"))

# Check that the exported integrated table has the correct dimensions
dim(read.delim(file.path(integration_dir, "Integrated_table.tsv")))

# List the final files required for Manual 3B
final_files <- c(
  "Integrated_table.tsv",
  "E4F1_vs_expression.png",
  "H3K27ac_vs_expression.png",
  "H3K4me3_vs_expression.png",
  "H3K27me3_vs_expression.png",
  "Correlation_heatmap.png",
  "Multiple_regression_results.txt"
)

# Check that all files exist
file_check <- data.frame(
  File = final_files,
  Exists = file.exists(file.path(integration_dir, final_files))
)

# Display the results
print(file_check)

# Confirm that all seven files exist
all(file_check$Exists)
