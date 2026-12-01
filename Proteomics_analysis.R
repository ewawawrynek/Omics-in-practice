# PROTEOMICS AND RNA-SEQ INTEGRATION
# This script starts with a protein intensity table.
# It also needs DESeq2 results for 4d vs 0h.
# PANTHER and DAVID are run on their websites. 



# 01. Load packages.
library(tidyverse)
library(SummarizedExperiment)
library(DEP)
library(EnhancedVolcano)

# All relative paths below start in this folder.
setwd("~/Desktop/Omics_in_practice/proteomics")

# Create the output directories. showWarnings = FALSE prevents warnings from 
# being displayed if the directory already exists.
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# file.exists() checks whether the specified file exists. It returns TRUE or FALSE.
# stopifnot() stops the script if the condition is not TRUE.
stopifnot(file.exists("data/Proper_filtered_DMSO_and_DMSO_drug_omics.txt"))



# 02. Import the protein intensity table.
# header = TRUE tells R that the first row contains column names.
# check.names = FALSE preserves these original column names.
# na.strings = c("", "NA", "NaN") tells R to interpret empty cells, NA and NaN 
# as missing values.
protein_raw <- read.delim(
  "data/Proper_filtered_DMSO_and_DMSO_drug_omics.txt",
  header = TRUE,
  check.names = FALSE,
  na.strings = c("", "NA", "NaN")
)

# Create a character vector containing the names of the six intensity columns.
# The first three are drug-treated samples. The last three are DMSO controls.
intensity_columns <- c(
  "int_DMSO_drug_1",
  "int_DMSO_drug_2",
  "int_DMSO_drug_3",
  "int_DMSO_1",
  "int_DMSO_2",
  "int_DMSO_3"
)

# Create the experimental design.
# label = intensity_columns uses the six intensity column names as sample identifiers.
# condition = rep(c("drug", "DMSO"), each = 3) repeats each condition three times.
# Output: "drug" "drug" "drug" "DMSO" "DMSO" "DMSO"
# replicate = rep(1:3, times = 2) repeats the entire sequence of numbers twice.
# Output: 1 2 3 1 2 3
experimental_design <- data.frame(
  label = intensity_columns,
  condition = rep(c("drug", "DMSO"), each = 3),
  replicate = rep(1:3, times = 2)
)

# Validation
# First, confirm that all required columns exist in protein_raw.
# Next, confirm that the sample names in the label column of experimental_design
# are in the same order as the intensity column names in protein_raw.
# Next, confirm that each condition contains three samples.
# Lastly, use sapply() to apply is.numeric() to each intensity column separately
# and all() to confirm that all six intensity columns contain numerical data.
stopifnot(
  all(c("Protein.Group", "Protein.Names", "Genes",
        "First.Protein.Description", "Protein", intensity_columns) %in%
        colnames(protein_raw)),
  identical(experimental_design$label, colnames(protein_raw)[5:10]),
  all(table(experimental_design$condition) == 3),
  all(sapply(protein_raw[intensity_columns], is.numeric))
)

# Show the number of rows and columns in protein_raw.
# Then show the entire experimental_design data frame.
print(dim(protein_raw))
print(experimental_design)



# 03. Create unique protein group identifiers and log2-transform the intensities
# make_unique() takes the first gene symbol from each Genes entry and puts it
# in a new column called name.
# It also takes the first accession number from each Protein.Group entry
# and puts it in a new column called ID.
# If no gene symbol is available, the first accession number is also used
# in the name column.
# If there are repeated names, numerical suffixes are added to make them
# unique (e.g. E4F1, E4F1.1, E4F1.2).
# delim = ";" tells R that the different gene symbols or accession numbers
# within one entry are separated by semicolons.
protein_unique <- DEP::make_unique(
  protein_raw,
  names = "Genes",
  ids = "Protein.Group",
  delim = ";"
)

# match() searches for each intensity column name among the column names
# of protein_unique and returns its numerical position.
# For example, int_DMSO_drug_1 is the 5th column in the data frame,
# so match() returns 5 for this column.
# intensity_indices therefore contains the numbers 5, 6, 7, 8, 9 and 10.
# We need these numerical positions for make_se() later.
intensity_indices <- match(
  intensity_columns,
  colnames(protein_unique)
)

# Validation.
# If match() cannot find a column name, it returns NA.
# !anyNA(intensity_indices) checks whether all intensity columns were found.
# anyDuplicated(protein_unique$name) returns the position of the first
# duplicated name. If no duplicated names exist, it returns 0.
# stopifnot() stops the script if either of these conditions is not met.
stopifnot(!anyNA(intensity_indices), anyDuplicated(protein_unique$name) == 0)

# Extract the original intensity measurements.
# protein_unique[, intensity_indices] selects all rows of the intensity columns.
# as.matrix() converts the selected data into a matrix.
raw_intensities <- as.matrix(protein_unique[, intensity_indices])

# Validation.
# Each intensity value must EITHER be NA or a finite number greater than
# or equal to 0.
# is.na() returns TRUE for missing values.
# is.finite() checks whether a value is finite.
# & means that both conditions must be met.
# | means that at least one of the conditions must be met.
# all() checks whether every intensity value meets our requirements.
# Missing values and zeros are allowed, but negative and infinite values
# are not allowed.
stopifnot(all(is.na(raw_intensities) |
                (is.finite(raw_intensities) & raw_intensities >= 0)))

# Create the SummarizedExperiment object.
# The SummarizedExperiment object contains three main components:
# assay stores the log2-transformed intensity values.
# Each row is named using the name column generated by make_unique().
# Each column is named using its sample ID (e.g. drug_1, DMSO_3).
# We can access the intensity matrix using assay(protein_se).
# rowData stores protein annotations (Protein.Group, Protein.Names, Genes,
# First.Protein.Description, Protein, name and ID).
# We can access them using rowData(protein_se).
# colData stores sample annotations (sample names, conditions, replicate
# numbers and sample IDs).
# DEP generates sample IDs by combining the condition and replicate number
# (e.g. drug_1, DMSO_3).
# We can access the sample annotations using colData(protein_se).

# columns specifies the numerical positions of the intensity columns.
# expdesign specifies the data frame containing sample names, conditions
# and replicate numbers.
# make_se() converts positive intensities to log2 and zeros to NA.
protein_se <- DEP::make_se(
  protein_unique,
  columns = intensity_indices,
  expdesign = experimental_design
)

# Validation.
# Check that the number of rows remains unchanged and that
# all six intensity columns are retained.
stopifnot(nrow(protein_se) == nrow(protein_raw), ncol(protein_se) == 6)

# Count missing intensity measurements in each sample.
# assay() extracts the intensity matrix from protein_se.
# is.na() returns TRUE for missing values and FALSE for non-missing values.
# colSums() counts the number of TRUE values in each column
# because TRUE is treated as 1 and FALSE as 0.
# We therefore obtain the number of missing intensity measurements
# for each of the six samples.
print(colSums(is.na(assay(protein_se))))



# 04. Filter protein groups
# Retain protein groups with at least two observed measurements
# in each condition.
# Extract the log2-transformed intensity matrix from protein_se
protein_matrix <- assay(protein_se)

# Identify which samples belong to the drug and DMSO conditions
# Extract the condition column from colData(protein_se) and compare
# each value to "drug" or "DMSO".
# This creates two logical vectors (TRUE/FALSE).
# drug_samples: TRUE TRUE TRUE FALSE FALSE FALSE
# dmso_samples: FALSE FALSE FALSE TRUE TRUE TRUE
drug_samples <- colData(protein_se)$condition == "drug"
dmso_samples <- colData(protein_se)$condition == "DMSO"

# Count the number of observed measurements (non-NA values) for each
# protein group (row), separately for the drug and DMSO conditions.
# [, drug_samples] selects all rows but only the drug-treated samples.
# is.na() returns TRUE for missing values and FALSE for observed values.
# ! reverses TRUE and FALSE.
# rowSums() counts the observed measurements in each row because
# R treats TRUE as 1 and FALSE as 0.
valid_drug <- rowSums(
  !is.na(protein_matrix[, drug_samples])
)

valid_dmso <- rowSums(
  !is.na(protein_matrix[, dmso_samples])
)

# Create a logical vector indicating which protein groups (rows) have
# at least two observed measurements in each condition.
# & means that both requirements must be fulfilled.
# TRUE: at least two observed measurements in each condition.
# FALSE: fewer than two observed measurements in at least one condition.
keep_both <- valid_drug >= 2 & valid_dmso >= 2

# Retain only protein groups (rows) for which keep_both is TRUE.
# The empty space after the comma means that all the columns
# are retained.
# Since protein_se is a SummarizedExperiment object, rowData() is also 
# automatically filtered. But colData() remains unchanged.
protein_filtered <- protein_se[keep_both, ]

# Validation
# Check the number of retained protein groups and samples.
# Output: 9849 protein groups (rows) and 6 samples (columns).
dim(protein_filtered)



# 05. Apply VSN normalization
protein_normalized <- DEP::normalize_vsn(protein_filtered)



# 06. Imputation
# Imputation replaces missing measurements with estimated values.
# Set a random seed to make the imputation reproducible.
set.seed(123)

# Impute missing protein intensities using BPCA (Bayesian Principal Component Analysis).
# BPCA identifies patterns of protein abundance across the dataset
# and uses these patterns to estimate missing intensity values.
# MinProb assumes that measurements are missing due to low protein abundance
# and replaces them with values drawn from a low-intensity distribution.
# In the dzijlmans workflow, MinProb is used for protein groups that are
# completely missing in at least one condition.
# We use BPCA only, rather than mixed imputation (BPCA + MinProb), because our
# filtering ensures that no protein group is completely missing in either condition.
protein_imputed <- DEP::impute(
  protein_normalized,
  fun = "bpca"
)



# 08. Principal component analysis (PCA)
# Perform PCA on normalized and imputed protein intensities.
# assay() extracts the intensity matrix from the SummarizedExperiment object.
# t() transposes the matrix so samples are rows and protein groups are columns.
# This is required because prcomp() expects observations as rows and variables as columns.
# center = TRUE subtracts the mean intensity of each protein group from each of its measurements.
# scale. = FALSE means that the centered measurements are not divided by their standard deviation.
# Scaling would give all protein groups a variance of 1.
# We already applied VSN to reduce the dependence of variance on protein abundance.
# We do not scale the data further because we want to preserve differences in variability between protein groups.
protein_pca <- prcomp(
  t(assay(protein_imputed)),
  center = TRUE,
  scale. = FALSE
)

# Calculate the percentage of total variance explained by each PC.
# protein_pca$sdev is a vector containing the standard deviation of each PC.
# protein_pca$sdev^2 calculates the variance associated with each PC.
# This is because variance is the square of the standard deviation.
# sum(protein_pca$sdev^2) calculates the total variance across all PCs.
# We divide the variance of each PC by the total variance.
# We multiply the result by 100 to obtain the percentage of variance explained by each PC.
variance_explained <- (
  protein_pca$sdev^2 / sum(protein_pca$sdev^2)
) * 100

# Create a data frame containing sample names, PCA scores and experimental conditions.
# protein_pca$x is a matrix containing the PCA scores.
# Each row represents a sample and each column represents a PC.
# The scores tell us where each sample is located along each PC.
# rownames() extracts the sample names from the matrix.
# [, 1] selects the PC1 scores for all samples.
# [, 2] selects the PC2 scores for all samples.
# We get the condition of each sample (drug or DMSO) from colData().
# row.names = NULL assigns numerical row names instead of sample names.
# The resulting data frame has 6 rows (samples) and 4 columns.
pca_data <- data.frame(
  sample = rownames(protein_pca$x),
  PC1 = protein_pca$x[, 1],
  PC2 = protein_pca$x[, 2],
  condition = colData(protein_imputed)$condition,
  row.names = NULL
)

# Generate the PCA plot.
# PC1 scores are plotted on the x-axis and PC2 scores on the y-axis.
# Each point represents one sample and is colored according to its condition.
# geom_point() draws the points and size = 4 specifies their size.
# geom_text_repel() adds a text label next to each point.
# aes(label = sample) specifies that the sample names are used as labels.
# The function automatically adjusts the positions of the labels to reduce overlap
# with other labels and points, without changing the positions of the points.
# show.legend = FALSE prevents the text labels from appearing in the legend.
# labs() specifies the plot title, axis labels and legend title.
# round() rounds the percentages of variance explained to one decimal place.
# paste0() combines the PC name with its percentage of variance explained.
# theme_bw() applies a black-and-white plot theme.
pca_plot <- ggplot(
  pca_data,
  aes(x = PC1, y = PC2, colour = condition)
) +
  geom_point(size = 4) +
  ggrepel::geom_text_repel(
    aes(label = sample),
    show.legend = FALSE
  ) +
  labs(
    title = "PCA of proteomics samples",
    x = paste0(
      "PC1 (", round(variance_explained[1], 1), "%)"
    ),
    y = paste0(
      "PC2 (", round(variance_explained[2], 1), "%)"
    ),
    colour = "Condition"
  ) +
  theme_bw()

# Display the PCA plot.
print(pca_plot)

# Save the PCA plot as a PNG file.
# Specify which plot to save using plot = pca_plot.
# The plot dimensions are specified in inches.
# dpi = 300 specifies the image resolution (300 dots per inch).
ggsave(
  filename = "figures/proteomics_PCA.png",
  plot = pca_plot,
  width = 7,
  height = 6,
  dpi = 300
)



# 09. Test for differential protein abundance
# protein_imputed is the SummarizedExperiment object containing
# normalized and imputed protein intensities (assay), protein
# annotations (rowData) and sample information (colData).
# test_diff() uses limma to perform moderated t-tests.
# type = "manual" allows us to specify which conditions to compare.
# test = "drug_vs_DMSO" compares drug-treated samples against
# DMSO controls, using drug minus DMSO.
protein_diff <- DEP::test_diff(
  protein_imputed,
  type = "manual",
  test = "drug_vs_DMSO"
)

# Extract the protein annotations and statistical results.
# They are stored in rowData(protein_diff).
# They include protein annotations (e.g. Protein.Group) and
# statistical results (e.g. abundance differences, p-values
# and DEP q-values).
# as.data.frame() converts the extracted data into a data frame.
protein_statistics <- as.data.frame(
  rowData(protein_diff)
)

# Confirm that the abundance difference represents drug minus DMSO.
# This is required by Manual B.
# assay(protein_imputed) extracts the intensity matrix.
# Protein groups are rows and samples are columns.
# drug_samples and dmso_samples are logical vectors that allow
# us to select the samples belonging to each condition.
# rowMeans() calculates the mean intensity of each protein group
# across the three samples in each condition separately.
# We then subtract the mean abundance in the DMSO condition
# from the mean abundance in the drug condition.
# Since we applied VSN, the resulting values are VSN-normalized
# abundance differences, not exact log2 fold changes.
calculated_difference <- rowMeans(
  assay(protein_imputed)[, drug_samples]
) - rowMeans(
  assay(protein_imputed)[, dmso_samples]
)

# Compare our calculated abundance differences with those returned by DEP.
# unname() removes the names attached to our calculated values.
# all.equal() checks whether the numerical values are approximately equal.
# Small differences due to numerical precision are allowed.
# isTRUE() checks whether all.equal() returned TRUE.
# stopifnot() stops the script if the values do not agree.
stopifnot(
  isTRUE(all.equal(
    unname(calculated_difference),
    protein_statistics$drug_vs_DMSO_diff
  ))
)

# Adjust the nominal p-values using the Benjamini-Hochberg method
# to account for multiple testing.
# We adjust the p-values of all tested protein groups together.
# The adjusted p-values are stored in a new column called padj_BH.
# These are different from the q-values calculated by DEP.
# We use BH-adjusted p-values as our main significance measure.
protein_statistics$padj_BH <- p.adjust(
  protein_statistics$drug_vs_DMSO_p.val,
  method = "BH"
)

# Define the significance threshold for BH-adjusted p-values.
# We do not require a minimum protein abundance difference.
alpha <- 0.05

# Classify protein groups based on statistical significance
# and the direction of their VSN-normalized abundance change.
# mutate() adds two new columns to the data frame:
# significant and regulation.
# The significant column contains TRUE or FALSE for each protein group.
# A protein group is significant if its BH-adjusted p-value is
# smaller than 0.05.
# There is no minimum abundance difference required for significance.
# case_when() assigns a value to the regulation column
# based on the following conditions:
# Upregulated: significant is TRUE and the abundance difference
# (stored in drug_vs_DMSO_diff) is greater than 0.
# This means that protein abundance is significantly higher
# in the drug condition than in the DMSO condition.
# Downregulated: significant is TRUE and the abundance difference
# is smaller than 0.
# This means that protein abundance is significantly lower
# in the drug condition than in the DMSO condition.
# Not significant: neither of the previous conditions is met.
# This includes protein groups that do not pass the significance
# threshold or have an abundance difference of exactly 0.
protein_statistics <- protein_statistics |>
  dplyr::mutate(
    significant = padj_BH < alpha,
    
    regulation = dplyr::case_when(
      significant & drug_vs_DMSO_diff > 0 ~ "Upregulated",
      significant & drug_vs_DMSO_diff < 0 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )

# table() counts how many protein groups belong to each
# category in the regulation column.
# print() displays the numbers of upregulated, downregulated
# and nonsignificant protein groups.
print(table(protein_statistics$regulation))



# 10. Volcano plot
# Use the regulation column in protein_statistics to select the color
# for each protein group.
# For example, if a protein group has "Upregulated" in the regulation
# column, it gets "firebrick" as its color.
# The resulting vector contains one element per protein group (row).
# Each element has a name (the regulation category) and a value (the color).
# For example, "Not significant" is the name and "grey75" is the value.
# The order of the elements matches the order of the rows in protein_statistics.
# EnhancedVolcano uses the names of the elements to create the legend
# and their values to color the points.
point_colours <- c(
  "Upregulated" = "firebrick",
  "Downregulated" = "steelblue",
  "Not significant" = "grey75"
)[protein_statistics$regulation]

# Generate a volcano plot using EnhancedVolcano.
# Each point represents one protein group.
# The x-axis represents the VSN-normalized abundance difference.
# Negative values indicate lower abundance in the drug condition.
# Positive values indicate higher abundance in the drug condition.
# The y-axis represents the negative log10-transformed BH-adjusted p-values.
# EnhancedVolcano performs the negative log10 transformation automatically.
# Smaller adjusted p-values appear higher in the plot.
# lab contains empty strings because we do not want to label individual proteins.
# pCutoff specifies our BH-adjusted p-value threshold (0.05).
# FCcutoff is set to 0 because we do not require a minimum abundance difference.
# colCustom assigns colors based on the regulation column.
# pointSize determines the size of the points.
# colAlpha determines the transparency of the points.
# ylim sets the range of the y-axis to 0-6.
volcano_plot <- EnhancedVolcano::EnhancedVolcano(
  protein_statistics,
  lab = rep("", nrow(protein_statistics)),
  x = "drug_vs_DMSO_diff",
  y = "padj_BH",
  pCutoff = alpha,
  FCcutoff = 0,
  colCustom = point_colours,
  pointSize = 1.5,
  colAlpha = 0.6,
  title = "Differential protein abundance",
  subtitle = "Drug vs. DMSO",
  xlab = "Abundance difference (VSN)",
  ylab = expression(-log[10]("BH-adjusted p-value")),
  ylim = c(0, 6),
  legendPosition = "right"
)

# Display the volcano plot.
print(volcano_plot)

# Save the volcano plot as a PNG file.
ggsave(
  filename = "figures/proteomics_volcano.png",
  plot = volcano_plot,
  width = 9,
  height = 7,
  dpi = 300
)



# 11. Export the protein-level results
# Save protein_statistics as a TSV file.
# It contains the protein annotations, VSN-normalized abundance
# differences, p-values, adjusted p-values and regulation categories.
# sep = "\t" separates the columns using tabs.
# row.names = FALSE prevents the row names from being exported.
write.table(
  protein_statistics,
  file = "results/proteomics_results.tsv",
  sep = "\t",
  row.names = FALSE
)




# 12-16. Map protein groups to unique gene identities
library(org.Hs.eg.db)

# Create a function that maps recognized identifiers to gene symbols
# and Entrez IDs using the human gene annotation database.
get_mapping <- function(ids, keytype) {
  AnnotationDbi::select(
    org.Hs.eg.db,
    keys = intersect(
      ids, AnnotationDbi::keys(org.Hs.eg.db, keytype = keytype)
    ),
    keytype = keytype,
    columns = setdiff(c("SYMBOL", "ENTREZID"), keytype)
  )
}

# Extract the original gene annotations for all protein groups.
# Identify annotations that contain a single gene symbol.
gene_symbols <- trimws(protein_statistics$Genes)

single_gene <- !is.na(gene_symbols) &
  gene_symbols != "" &
  !grepl(";", gene_symbols)

# Map recognized gene symbols to Entrez IDs.
# Retain only gene symbols that map to exactly one Entrez ID.
direct_mapping <- get_mapping(gene_symbols[single_gene], "SYMBOL")

valid_symbol <- single_gene &
  gene_symbols %in% direct_mapping$SYMBOL

direct_mapping_unique <- direct_mapping |>
  dplyr::filter(!is.na(ENTREZID)) |>
  distinct() |>
  group_by(SYMBOL) |>
  dplyr::filter(n() == 1) |>
  ungroup() |>
  transmute(
    original_gene = SYMBOL,
    gene_symbol = SYMBOL,
    entrez_id = ENTREZID,
    mapping_method = "Direct symbol"
  )

# Map unrecognized gene symbols using alternative gene names (aliases).
# Retain only aliases that map to one gene symbol and one Entrez ID.
alias_mapping <- get_mapping(
  gene_symbols[single_gene & !valid_symbol], "ALIAS"
)

alias_mapping_unique <- alias_mapping |>
  group_by(ALIAS) |>
  dplyr::filter(
    n_distinct(ENTREZID, na.rm = TRUE) == 1,
    n_distinct(SYMBOL, na.rm = TRUE) == 1
  ) |>
  ungroup() |>
  dplyr::filter(!is.na(SYMBOL), !is.na(ENTREZID)) |>
  distinct() |>
  transmute(
    original_gene = ALIAS,
    gene_symbol = SYMBOL,
    entrez_id = ENTREZID,
    mapping_method = "Gene alias"
  )

# Create a table containing the standardized gene symbols and Entrez IDs.
# Each row represents one protein group.
# Protein groups without an accepted mapping have missing gene identities.
gene_annotation <- protein_statistics |>
  transmute(name, original_gene = gene_symbols) |>
  left_join(
    bind_rows(direct_mapping_unique, alias_mapping_unique),
    by = "original_gene"
  )

# Extract UniProt accessions from protein groups without a recognized
# gene symbol or a resolved alias.
# Separate accessions that belong to the same protein group.
# Each row now represents one accession within a protein group.
protein_accessions <- protein_statistics |>
  dplyr::filter(!valid_symbol & is.na(gene_annotation$entrez_id)) |>
  transmute(name, accession = Protein.Group) |>
  separate_rows(accession, sep = ";") |>
  mutate(accession = trimws(accession)) |>
  distinct()

# Map the UniProt accessions to gene symbols and Entrez IDs.
# Retain a protein group only if all its accessions can be mapped
# and they all map to the same gene.
uniprot_unique <- protein_accessions |>
  left_join(
    get_mapping(protein_accessions$accession, "UNIPROT"),
    by = c("accession" = "UNIPROT"),
    relationship = "many-to-many"
  ) |>
  group_by(name) |>
  dplyr::filter(
    n_distinct(ENTREZID, na.rm = TRUE) == 1,
    n_distinct(SYMBOL, na.rm = TRUE) == 1,
    n_distinct(accession) ==
      n_distinct(accession[!is.na(ENTREZID) & !is.na(SYMBOL)])
  ) |>
  ungroup() |>
  dplyr::filter(!is.na(SYMBOL), !is.na(ENTREZID)) |>
  distinct(name, SYMBOL, ENTREZID)

# For protein groups with unresolved aliases, retain the UniProt mapping
# only if it agrees with one of the gene identities associated with the alias.
uniprot_unique <- uniprot_unique |>
  left_join(
    gene_annotation[, c("name", "original_gene")],
    by = "name"
  ) |>
  dplyr::filter(
    !original_gene %in% alias_mapping$ALIAS |
      paste(original_gene, ENTREZID) %in%
      paste(alias_mapping$ALIAS, alias_mapping$ENTREZID)
  ) |>
  transmute(
    name,
    gene_symbol = SYMBOL,
    entrez_id = ENTREZID,
    mapping_method = "UniProt"
  )

# Add the accepted UniProt mappings to gene_annotation.
# The resulting table contains the original gene annotation,
# standardized gene symbol, Entrez ID and mapping method
# for each protein group.
gene_annotation <- rows_update(
  gene_annotation,
  uniprot_unique,
  by = "name"
) |>
  mutate(mapping_method = coalesce(mapping_method, "Unresolved"))

# Add the standardized gene annotations to the statistical results.
protein_annotated <- protein_statistics |>
  left_join(gene_annotation, by = "name")

# Remove protein groups without a gene symbol or Entrez ID.
# Remove all protein groups associated with duplicated gene identities.
# The resulting data frame contains one protein group per gene.
# It retains the original statistical results and regulation categories.
protein_one <- protein_annotated |>
  dplyr::filter(!is.na(gene_symbol), !is.na(entrez_id)) |>
  add_count(entrez_id, name = "protein_groups_per_gene") |>
  add_count(gene_symbol, name = "protein_groups_per_symbol") |>
  dplyr::filter(
    protein_groups_per_gene == 1,
    protein_groups_per_symbol == 1
  )

# Save the statistical results of protein groups with unique gene identities.
write.table(
  protein_one,
  file = "results/proteomics_unique_genes.tsv",
  sep = "\t",
  row.names = FALSE
)

# The resulting data frame (protein_one) contains the original protein
# annotations and statistical results, as well as standardized gene
# symbols (gene_symbol) and Entrez IDs (entrez_id).
# Each gene symbol and each Entrez ID appears only once in protein_one.
# All protein groups associated with duplicated gene symbols or Entrez IDs
# were removed.
# We use these identifiers for functional enrichment and integration
# with the RNA-seq results.




# 17. Prepare protein lists for functional enrichment
# Create two data frames from protein_one.
# protein_up contains all rows with "Upregulated" in the regulation column.
# protein_down contains all rows with "Downregulated" in the regulation column.
protein_up <- protein_one |>
  dplyr::filter(regulation == "Upregulated")

protein_down <- protein_one |>
  dplyr::filter(regulation == "Downregulated")

# Create three text files containing gene symbols:
# 1. Gene symbols of upregulated protein groups.
# 2. Gene symbols of downregulated protein groups.
# 3. Gene symbols of all protein groups in protein_one (background).
# The background contains both significant and nonsignificant protein groups.
# writeLines() writes each element of a vector on a separate line in a file.
# The first argument tells R what to export.
# In our case, this is the gene_symbol column.
# The second argument tells R what to name the file and where to save it.
# Each gene symbol gets its own line.
# No column headers or row names are added.
writeLines(protein_up$gene_symbol, "results/protein_up.txt")
writeLines(protein_down$gene_symbol, "results/protein_down.txt")
writeLines(protein_one$gene_symbol, "results/protein_background.txt")

# Create the same three files but use Entrez IDs instead of gene symbols.
# We therefore export the entrez_id column.
# Each Entrez ID gets its own line.
# We use these files for functional enrichment in DAVID.
writeLines(protein_up$entrez_id, "results/protein_up_entrez.txt")
writeLines(protein_down$entrez_id, "results/protein_down_entrez.txt")
writeLines(protein_one$entrez_id, "results/protein_background_entrez.txt")

# Create the same three files but add "GeneID:" before each Entrez ID.
# We use paste0() to do this.
# For example, 7157 becomes GeneID:7157.
# Each line contains one Entrez ID with "GeneID:" in front of it.
# We use these files for functional enrichment in PANTHER.
writeLines(
  paste0("GeneID:", protein_up$entrez_id),
  "results/protein_up_prefixed.txt"
)

writeLines(
  paste0("GeneID:", protein_down$entrez_id),
  "results/protein_down_prefixed.txt"
)

writeLines(
  paste0("GeneID:", protein_one$entrez_id),
  "results/protein_background_prefixed.txt"
)

# Output: nine text files containing three gene lists
# (upregulated, downregulated and background) in three different formats
# (gene symbols, Entrez IDs and prefixed Entrez IDs).

# Manual website step:
# Run PANTHER with the prefixed protein up and down lists separately.
# Use the prefixed protein background, Homo sapiens, Fisher exact and FDR.
# Export GO Biological Process, Molecular Function and Cellular Component.
# Run DAVID with the unprefixed Entrez up and down lists separately.
# Use the unprefixed protein background, Homo sapiens and Entrez Gene ID.
# Use GOTERM_BP_ALL, KEGG_PATHWAY and REACTOME_PATHWAY.
# Set EASE and Count to 1. Save the complete charts under results/.
# The individual protein interpretation table and extra sensitivity analyses
# were intentionally skipped. Do not add them here.



# 18. Import and filter protein DAVID results
# Import the DAVID results for upregulated and downregulated proteins.
# Both data frames contain significant and nonsignificant terms.
# check.names = FALSE preserves the original column names.
david_up <- read.csv(
  "results/DAVID_protein_up_annotation.csv",
  check.names = FALSE
)

david_down <- read.csv(
  "results/DAVID_protein_down_annotation.csv",
  check.names = FALSE
)

# Retain only terms with a Benjamini-adjusted p-value smaller than 0.05.
# Sort the terms from the smallest to the largest adjusted p-value.
# The resulting data frames contain only significantly enriched terms.
# All original columns are retained.
david_up_significant <- david_up |>
  dplyr::filter(Benjamini < 0.05) |>
  dplyr::arrange(Benjamini)

david_down_significant <- david_down |>
  dplyr::filter(Benjamini < 0.05) |>
  dplyr::arrange(Benjamini)

# Save the significant enrichment results as TSV files.
write.table(
  david_up_significant,
  "results/DAVID_protein_up_significant.tsv",
  sep = "\t",
  row.names = FALSE
)

write.table(
  david_down_significant,
  "results/DAVID_protein_down_significant.tsv",
  sep = "\t",
  row.names = FALSE
)



# 20. Import the RNA-seq differential expression results
# Load the DESeq2 results for 4d vs. 0h.
# We already performed the RNA-seq differential expression analysis.
library(DESeq2)
res_4d <- readRDS("data/res_4d.rds")

# Convert the DESeq2 results into a data frame.
# Each row represents one gene.
# The row names contain Ensembl gene IDs.
# Store these IDs in a new column called gene_id_original.
rna_results <- as.data.frame(res_4d)
rna_results$gene_id_original <- rownames(rna_results)

# Remove the version number from each Ensembl gene ID.
# For example, ENSG00000225630.1 becomes ENSG00000225630.
# We store these IDs in a new column called gene_id.
# We need these IDs to obtain gene symbols and Entrez IDs.
rna_results$gene_id <- sub(
  "\\.[0-9]+$",
  "",
  rna_results$gene_id_original
)

# rna_results is a data frame containing the original DESeq2
# results for 4d vs. 0h and two additional columns:
# gene_id_original: Ensembl gene IDs with version numbers.
# gene_id: Ensembl gene IDs without version numbers.
# The data frame contains 10366 rows and 8 columns.



# 21. Map RNA Ensembl IDs to gene symbols and Entrez IDs
# Obtain gene symbols and Entrez IDs for our Ensembl gene IDs.
# The resulting data frame contains three columns:
# ENSEMBL, SYMBOL and ENTREZID.
rna_mapping <- get_mapping(rna_results$gene_id, "ENSEMBL")

# Remove rows with missing gene symbols or Entrez IDs.
# Remove identical rows.
# Keep only Ensembl IDs that map to one gene symbol and Entrez ID pair.
rna_mapping_unique <- rna_mapping |>
  dplyr::filter(!is.na(SYMBOL), SYMBOL != "", !is.na(ENTREZID)) |>
  dplyr::distinct(ENSEMBL, SYMBOL, ENTREZID) |>
  dplyr::group_by(ENSEMBL) |>
  dplyr::filter(n() == 1) |>
  dplyr::ungroup()

# Match the Ensembl IDs in rna_results to those in rna_mapping_unique.
# Add two new columns to rna_results: gene_symbol and entrez_id.
# Genes without an accepted mapping get NA in both columns.
rna_results <- rna_results |>
  dplyr::left_join(
    rna_mapping_unique |>
      dplyr::rename(
        gene_id = ENSEMBL,
        gene_symbol = SYMBOL,
        entrez_id = ENTREZID
      ),
    by = "gene_id"
  )

# rna_results now contains two additional columns:
# gene_symbol: the standardized gene symbol.
# entrez_id: the Entrez ID of the gene.
# Genes that could not be mapped to one gene symbol and Entrez ID
# have NA in both columns.
# The data frame now contains 10366 rows and 10 columns.



# 22. Retain RNA genes with accepted mappings
# Create a new data frame called rna_one by filtering rna_results.
# Remove rows with NA in the gene_symbol column.
# Remove rows with an empty gene symbol ("").
# Remove rows with NA in the entrez_id column.
# This means that each retained row has both a gene symbol and an Entrez ID.
rna_one <- rna_results |>
  dplyr::filter(
    !is.na(gene_symbol),
    gene_symbol != "",
    !is.na(entrez_id)
  )

# Output: rna_one contains 9921 rows and 10 columns.
# We removed 445 rows from rna_results because we could not assign
# a gene symbol and Entrez ID to these genes.
# In our dataset, each gene symbol and each Entrez ID appears only once
# in rna_one.
# No columns were added or removed.
# The original DESeq2 results of the retained genes remain unchanged.
# rna_results still contains all 10366 genes.
# We will use rna_one for functional enrichment and RNA-protein integration.

# Save the complete DESeq2 results with the added gene annotations.
write.table(
  rna_results,
  file = "data/rna_deseq2_results.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Save the filtered DESeq2 results.
# This file contains only genes with an accepted gene symbol and Entrez ID.
write.table(
  rna_one,
  file = "results/rna_one_to_one.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)



# 23. Prepare and merge RNA and protein results
# Create a data frame containing three columns:
# gene symbol, RNA log2 fold change and RNA adjusted p-value.
rna2 <- rna_one |>
  dplyr::transmute(
    gene_symbol,
    rna_log2FC = log2FoldChange,
    rna_padj = padj
  )

# Create a data frame containing three columns:
# gene symbol, protein abundance difference and protein adjusted p-value.
# protein_log2FC contains VSN-normalized abundance differences,
# not exact log2 fold changes.
prot2 <- protein_one |>
  dplyr::transmute(
    gene_symbol,
    protein_log2FC = drug_vs_DMSO_diff,
    protein_padj = padj_BH
  )

# Merge the two data frames using their gene symbols.
# Keep only genes that appear in both data frames.
# Each matched gene symbol must appear only once in each data frame.
matched <- dplyr::inner_join(
  rna2,
  prot2,
  by = "gene_symbol",
  relationship = "one-to-one"
)

# Output: matched contains 7569 rows and 5 columns.
# Each row represents a gene present in both datasets.
# Each row contains the gene symbol, RNA log2 fold change,
# protein abundance difference and the two adjusted p-values.



# 24. Classify regulation and calculate concordance
# Set the minimum absolute RNA log2 fold change to 1.
# We do not require a minimum protein abundance difference.
rna_lfc_cut <- 1

# Add four new columns to matched:
# rna_sig, protein_sig, same_direction and category.
matched <- matched |>
  dplyr::mutate(
    
    # rna_sig is TRUE if the RNA adjusted p-value is smaller than 0.05
    # and the absolute RNA log2 fold change is at least 1.
    # Otherwise, it is FALSE.
    rna_sig = rna_padj < alpha &
      abs(rna_log2FC) >= rna_lfc_cut,
    
    # protein_sig is TRUE if the protein adjusted p-value is
    # smaller than 0.05. Otherwise, it is FALSE.
    protein_sig = protein_padj < alpha,
    
    # sign() returns 1 for positive values, -1 for negative values
    # and 0 for zero.
    # same_direction is TRUE if the signs of the RNA and protein
    # abundance changes are the same. Otherwise, it is FALSE.
    same_direction = sign(rna_log2FC) == sign(protein_log2FC),
    
    # Assign each gene to one of five categories.
    # The category depends on rna_sig, protein_sig and same_direction.
    category = dplyr::case_when(
      rna_sig & protein_sig & same_direction ~
        "both, same direction",
      
      rna_sig & protein_sig & !same_direction ~
        "both, opposite direction",
      
      rna_sig & !protein_sig ~ "RNA only",
      
      !rna_sig & protein_sig ~ "protein only",
      
      TRUE ~ "neither"
    )
  )

# Count how many genes belong to each category.
# The resulting data frame contains two columns: category and n.
# n contains the number of genes in each category.
category_counts <- matched |>
  dplyr::count(category)

# Add a column containing the percentage of genes in each category.
# Divide the number of genes in each category by the total number
# of matched genes and multiply by 100.
category_counts$percentage <-
  100 * category_counts$n / nrow(matched)

print(category_counts)

# Count genes that meet both the RNA and protein significance criteria.
both_significant <- sum(
  matched$rna_sig & matched$protein_sig
)

# Count genes that are significant at both levels
# and change in the same direction.
concordant <- sum(
  matched$category == "both, same direction"
)

# Count genes that are significant at both levels
# but change in opposite directions.
discordant <- sum(
  matched$category == "both, opposite direction"
)

# Calculate the percentage of genes that change in the same direction
# among the genes that are significant at both levels.
percentage_concordance <- 100 * concordant / both_significant

print(percentage_concordance)

# Save the matched RNA and protein results with the new columns.
readr::write_tsv(
  matched,
  "results/rna_protein_matched.tsv"
)

# Save the number and percentage of genes in each category.
readr::write_tsv(
  category_counts,
  "results/category_counts.tsv"
)

# Output:
# matched contains 7569 rows and 9 columns.
# Each row represents a gene present in both datasets.
# We added four new columns to matched:
# rna_sig: TRUE if the RNA meets both significance criteria.
# protein_sig: TRUE if the protein adjusted p-value is smaller than 0.05.
# same_direction: TRUE if the RNA and protein abundance changes have
# the same sign (both positive, both negative or both zero).
# category: the regulation category assigned to each gene.

# category_counts is a data frame with 5 rows and 3 columns.
# Each row represents one of the five regulation categories.
# category contains the name of the category.
# n contains the number of genes in that category.
# percentage contains the percentage of all 7569 matched genes
# that belong to that category.
# both_significant: number of genes that meet both the RNA and
# protein significance criteria (588).
# concordant: number of these genes that change in the same direction (526).
# discordant: number of these genes that change in opposite directions (62).
# percentage_concordance: percentage of genes that change in the same
# direction among the genes that are significant at both levels.
# In our case, 526 / 588 * 100 = 89.46%.
# We do not divide by the total number of matched genes (7569).



# 25. Correlate RNA and protein abundance changes
# Calculate Spearman correlation between RNA and protein abundance changes.
# Spearman correlation uses the ranks of the values.
# It tells us whether genes with higher RNA log2 fold changes also
# tend to have higher protein abundance differences.
# We use all 7569 matched genes, not just significant genes.
spearman_result <- cor.test(
  matched$rna_log2FC,
  matched$protein_log2FC,
  method = "spearman",
  exact = FALSE
)

# Calculate Pearson correlation using the same genes.
# Pearson correlation measures how closely the values follow a straight line.
pearson_result <- cor.test(
  matched$rna_log2FC,
  matched$protein_log2FC,
  method = "pearson"
)

# Display the results of both correlation tests.
print(spearman_result)
print(pearson_result)

# Generate a scatterplot of RNA and protein abundance changes.
# Each point represents one matched gene.
# The x-axis represents the RNA log2 fold change.
# The y-axis represents the VSN-normalized protein abundance difference.
# The color of each point is determined by the category column.
# Add horizontal and vertical lines at 0.
# These lines separate positive and negative abundance changes.
# alpha = 0.75 makes the points partly transparent.
rna_protein_scatter <- ggplot(
  matched,
  aes(
    x = rna_log2FC,
    y = protein_log2FC,
    colour = category
  )
) +
  geom_hline(yintercept = 0, colour = "grey75") +
  geom_vline(xintercept = 0, colour = "grey75") +
  geom_point(alpha = 0.75) +
  labs(
    x = "RNA log2 fold change (4d vs. 0h)",
    y = "Protein abundance difference (drug vs. DMSO)",
    colour = "Classification"
  ) +
  theme_minimal(base_size = 12)

# Display the scatterplot.
print(rna_protein_scatter)

# Save the scatterplot as a PNG file.
ggsave(
  "figures/rna_protein_scatter.png",
  plot = rna_protein_scatter,
  width = 7,
  height = 5.5,
  dpi = 300
)

# Create a data frame containing the results of both correlation tests.
# Each row represents one correlation method.
# The columns contain the method, correlation coefficient,
# p-value and number of genes used in the test.
correlation_summary <- data.frame(
  method = c("Spearman", "Pearson"),
  coefficient = c(
    unname(spearman_result$estimate),
    unname(pearson_result$estimate)
  ),
  pvalue = c(
    spearman_result$p.value,
    pearson_result$p.value
  ),
  n_genes = nrow(matched)
)

# Save the correlation results.
write.table(
  correlation_summary,
  "results/rna_protein_correlations.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Output:
# spearman_result contains the results of the Spearman correlation test.
# pearson_result contains the results of the Pearson correlation test.
# rna_protein_scatter is a scatterplot containing 7569 points.
# correlation_summary is a data frame with 2 rows and 4 columns.
# Each row contains the results of one correlation test.



# 26. Prepare RNA-seq lists for functional enrichment
# Create two data frames from rna_one.
# rna_up contains genes with an adjusted p-value smaller than 0.05
# and a positive log2 fold change.
# rna_down contains genes with an adjusted p-value smaller than 0.05
# and a negative log2 fold change.
# We do not require a minimum absolute log2 fold change.
rna_up <- rna_one |>
  dplyr::filter(padj < 0.05, log2FoldChange > 0)

rna_down <- rna_one |>
  dplyr::filter(padj < 0.05, log2FoldChange < 0)

# Create the background for RNA-seq functional enrichment.
# Keep all genes with an adjusted p-value and a finite log2 fold change.
# The background contains both significant and nonsignificant genes.
rna_background <- rna_one |>
  dplyr::filter(!is.na(padj), is.finite(log2FoldChange))

# Create three text files containing gene symbols:
# 1. Gene symbols of upregulated RNA genes.
# 2. Gene symbols of downregulated RNA genes.
# 3. Gene symbols of all genes in rna_background.
# Each gene symbol gets its own line.
writeLines(rna_up$gene_symbol, "results/rna_up.txt")
writeLines(rna_down$gene_symbol, "results/rna_down.txt")
writeLines(rna_background$gene_symbol, "results/rna_background.txt")

# Create the same three files but use Entrez IDs instead of gene symbols.
# We therefore export the entrez_id column.
# Each Entrez ID gets its own line.
# We use these files for functional enrichment in DAVID.
writeLines(rna_up$entrez_id, "results/rna_up_entrez.txt")
writeLines(rna_down$entrez_id, "results/rna_down_entrez.txt")
writeLines(rna_background$entrez_id, "results/rna_background_entrez.txt")

# Create the same three files but add "GeneID:" before each Entrez ID.
# We use paste0() to do this.
# For example, 7157 becomes GeneID:7157.
# We use these files for functional enrichment in PANTHER.
writeLines(
  paste0("GeneID:", rna_up$entrez_id),
  "results/rna_up_prefixed.txt"
)

writeLines(
  paste0("GeneID:", rna_down$entrez_id),
  "results/rna_down_prefixed.txt"
)

writeLines(
  paste0("GeneID:", rna_background$entrez_id),
  "results/rna_background_prefixed.txt"
)

# Output:
# rna_up contains 1623 significantly upregulated genes.
# rna_down contains 1161 significantly downregulated genes.
# rna_background contains all 9921 RNA genes with accepted mappings
# and valid statistical results.
# All three data frames contain the same 10 columns as rna_one.
# We created nine text files containing three gene lists in three formats:
# gene symbols, Entrez IDs and Entrez IDs with "GeneID:" in front of them.

# Perform functional enrichment in PANTHER and DAVID.
# PANTHER:
# Use the Entrez IDs with "GeneID:" in front of them.
# Analyze the upregulated and downregulated gene lists separately.
# Use rna_background_prefixed.txt as the background.
# Select Homo sapiens, GO Biological Process, Fisher's exact test
# and FDR correction.

# DAVID:
# Use the Entrez IDs without "GeneID:".
# Analyze the upregulated and downregulated gene lists separately.
# Use rna_background_entrez.txt as the background.
# Select Homo sapiens and Entrez Gene ID.
# Select GOTERM_BP_ALL, KEGG_PATHWAY and REACTOME_PATHWAY.
# Set EASE and Count to 1.
# Save the complete results as CSV files.



# 27. Import and filter RNA-seq DAVID results
# Import the DAVID results for upregulated and downregulated RNA genes.
# Both data frames contain significant and nonsignificant terms.
# check.names = FALSE preserves the original column names.
david_rna_up <- read.csv(
  "results/DAVID_rna_up_annotation.csv",
  check.names = FALSE
)

david_rna_down <- read.csv(
  "results/DAVID_rna_down_annotation.csv",
  check.names = FALSE
)

# Keep only rows with a Benjamini-adjusted p-value smaller than 0.05.
# Sort the rows from the smallest to the largest adjusted p-value.
# Both data frames now contain only significantly enriched terms.
# No columns are added or removed.
david_rna_up_significant <- david_rna_up |>
  dplyr::filter(Benjamini < 0.05) |>
  dplyr::arrange(Benjamini)

david_rna_down_significant <- david_rna_down |>
  dplyr::filter(Benjamini < 0.05) |>
  dplyr::arrange(Benjamini)

# Save the significant enrichment results as TSV files.
write.table(
  david_rna_up_significant,
  "results/DAVID_rna_up_significant.tsv",
  sep = "\t",
  row.names = FALSE
)

write.table(
  david_rna_down_significant,
  "results/DAVID_rna_down_significant.tsv",
  sep = "\t",
  row.names = FALSE
)

# Output:
# david_rna_up contains all 9298 terms from the upregulated gene analysis.
# david_rna_down contains all 8766 terms from the downregulated gene analysis.
# david_rna_up_significant contains only the 293 significant terms.
# david_rna_down_significant contains only the 195 significant terms.
# All four data frames contain the original columns exported by DAVID.
# We will use the significant terms to compare RNA and protein
# functional enrichment results.



# 28. Compare significantly enriched terms between RNA and proteins
# Find terms that are significantly enriched in both the upregulated
# RNA gene list and the upregulated protein gene list.
# Use the Category and Full Term columns to match the terms.
# Category specifies the annotation database (GO BP, KEGG or Reactome).
# Full Term contains the full term identifier.
# Both columns must match for a term to be retained.
# Columns ending in _RNA contain the RNA enrichment results.
# Columns ending in _protein contain the protein enrichment results.
shared_up <- dplyr::inner_join(
  david_rna_up_significant,
  david_up_significant,
  by = c("Category", "Full Term"),
  suffix = c("_RNA", "_protein"),
  relationship = "one-to-one"
)

# Repeat the same procedure for downregulated RNA genes and proteins.
# The resulting data frame contains terms that are significantly
# enriched in both downregulated gene lists.
shared_down <- dplyr::inner_join(
  david_rna_down_significant,
  david_down_significant,
  by = c("Category", "Full Term"),
  suffix = c("_RNA", "_protein"),
  relationship = "one-to-one"
)

# Save the shared enrichment results for upregulated genes and proteins.
write.table(
  shared_up,
  "results/DAVID_RNA_protein_shared_up.tsv",
  sep = "\t",
  row.names = FALSE
)

# Save the shared enrichment results for downregulated genes and proteins.
write.table(
  shared_down,
  "results/DAVID_RNA_protein_shared_down.tsv",
  sep = "\t",
  row.names = FALSE
)

# Output:
# shared_up contains 21 terms that are significantly enriched
# among both upregulated RNA genes and upregulated proteins.
# shared_down contains 46 terms that are significantly enriched
# among both downregulated RNA genes and downregulated proteins.
# Each row represents one shared term.
# Each row contains the enrichment results from both analyses.
# No new statistical tests were performed.



# 29. Draw GO Biological Process enrichment dotplots
# Select GO Biological Process terms from the significant DAVID results.
# The rows are already sorted by adjusted p-value from smallest to largest.
# head(15) keeps the first 15 rows.
# Both data frames contain the 15 most significant GO BP terms.
rna_top15 <- david_rna_up_significant |>
  dplyr::filter(Category == "GOTERM_BP_ALL") |>
  head(15)

protein_top15 <- david_up_significant |>
  dplyr::filter(Category == "GOTERM_BP_ALL") |>
  head(15)

# Add a new column called Significance to both data frames.
# It contains the negative log10-transformed Benjamini-adjusted p-values.
# Smaller adjusted p-values produce larger Significance values.
# We use these values to color the dots.
rna_top15$Significance <- -log10(rna_top15$Benjamini)
protein_top15$Significance <- -log10(protein_top15$Benjamini)

# Generate a dotplot for upregulated RNA genes.
# Each dot represents one GO Biological Process term.
# The x-axis represents fold enrichment.
# The y-axis contains the names of the GO terms.
# reorder() orders the terms by fold enrichment.
# Terms with the highest fold enrichment appear at the top.
# Count determines the size of each dot.
# Terms associated with more genes have larger dots.
# Significance determines the color of each dot.
# Terms with smaller adjusted p-values are redder.
# Terms with larger adjusted p-values are bluer.
rna_plot <- ggplot(
  rna_top15,
  aes(
    x = `Fold Enrichment`,
    y = reorder(Term, `Fold Enrichment`),
    size = Count,
    colour = Significance
  )
) +
  geom_point() +
  scale_colour_gradient(
    low = "steelblue",
    high = "firebrick"
  ) +
  scale_size_continuous(range = c(3, 10)) +
  labs(
    title = "GO BP enrichment of upregulated genes",
    subtitle = "RNA-seq: 4d vs. 0h",
    x = "Fold enrichment",
    y = NULL,
    size = "Gene count",
    colour = expression(-log[10]("adj. p-value"))
  ) +
  theme_bw(base_size = 12)

print(rna_plot)

# Generate the same dotplot for upregulated proteins.
# We use the 15 most significant GO BP terms from protein_top15.
# The dot size represents the number of genes associated with each term.
# We use the same plot settings as for the RNA dotplot.
protein_plot <- ggplot(
  protein_top15,
  aes(
    x = `Fold Enrichment`,
    y = reorder(Term, `Fold Enrichment`),
    size = Count,
    colour = Significance
  )
) +
  geom_point() +
  scale_colour_gradient(
    low = "steelblue",
    high = "firebrick"
  ) +
  scale_size_continuous(range = c(3, 10)) +
  labs(
    title = "GO BP enrichment of upregulated proteins",
    subtitle = "Proteomics: drug vs. DMSO",
    x = "Fold enrichment",
    y = NULL,
    size = "Gene count",
    colour = expression(-log[10]("adj. p-value"))
  ) +
  theme_bw(base_size = 12)

print(protein_plot)

# Save both dotplots as PNG files.
# Both plots are 12 inches wide and 10 inches high.
# The resolution is 300 dots per inch.
ggsave(
  "results/RNA_GO_BP_upregulated_dotplot.png",
  plot = rna_plot,
  width = 12,
  height = 10,
  dpi = 300
)

ggsave(
  "results/Protein_GO_BP_upregulated_dotplot.png",
  plot = protein_plot,
  width = 12,
  height = 10,
  dpi = 300
)

# Save both dotplots as PDF files.
ggsave(
  "results/RNA_GO_BP_upregulated_dotplot.pdf",
  plot = rna_plot,
  width = 12,
  height = 10
)

ggsave(
  "results/Protein_GO_BP_upregulated_dotplot.pdf",
  plot = protein_plot,
  width = 12,
  height = 10
)

# Output:
# rna_top15 contains the 15 most significant GO BP terms
# associated with upregulated RNA genes.
# protein_top15 contains the 15 most significant GO BP terms
# associated with upregulated proteins.
# Both data frames contain the original DAVID columns and one new column
# called Significance.
# rna_plot and protein_plot are the two dotplots.
# Each dotplot contains 15 GO BP terms.
# Both plots are saved as PNG and PDF files.



# 30. Record software versions
# sessionInfo() provides information about the R session.
# This includes the R version, operating system and package versions.
# capture.output() captures this information as text.
# writeLines() saves the text in a file.
# We save this information so we know which software versions
# were used in our analysis.
writeLines(
  capture.output(sessionInfo()),
  "results/session_info.txt"
)

