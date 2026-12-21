# Define the main practical directory
base_dir <- "~/Desktop/Omics_in_practice"

# Define the multi-omics analysis directory
project_dir <- file.path(base_dir, "Multiomics_integration")

# Define the subdirectory paths
scripts_dir <- file.path(project_dir, "scripts")
files_dir <- file.path(project_dir, "files")
results_dir <- file.path(project_dir, "results")
plots_dir <- file.path(project_dir, "plots")


# EXERCISE 1
# 1. Build a multi-omics evidence table
# Identify files generated during previous analyses
# recursive = TRUE also searches all subdirectories
# pattern selects files with relevant extensions
available_files <- list.files(
  path = base_dir,
  recursive = TRUE,
  pattern = "\\.(tsv|txt|csv|xlsx|R|rds|RData|bed)$",
  ignore.case = TRUE
)

# Display the filenames on separate lines
cat(available_files, sep = "\n")

# Load the package used for data manipulation
library(dplyr)

# Import RNA-seq results 
# Import the complete annotated DESeq2 results (4d vs 0h)
# These results were exported during our previous
# RNA-seq and proteomics integration analysis

rna_results <- read.delim(
  file.path(base_dir, "proteomics/data/rna_deseq2_results.tsv")
)

# Establish the integration universe
# Select the RNA-seq columns relevant to the multi-omics analysis
# Rename the statistical columns to indicate that they come from RNA-seq
# Retain all genes, regardless of significance or annotation status
evidence <- rna_results |>
  dplyr::transmute(
    gene_id,
    gene_symbol,
    entrez_id,
    gene_id_original,
    rna_baseMean = baseMean,
    rna_log2FC = log2FoldChange,
    rna_pvalue = pvalue,
    rna_padj = padj
  )

# Import proteomics results
# Import the protein results with unique gene identities
# These results were generated during our previous proteomics analysis
protein_results <- read.delim(
  file.path(base_dir, "proteomics/results/proteomics_unique_genes.tsv")
)

# Prepare proteomics results for integration 
# Select the columns relevant to the multi-omics analysis
# Rename the columns to distinguish them from RNA-seq results
# Retain both BH-adjusted p-values and DEP q-values
protein_evidence <- protein_results |>
  dplyr::transmute(
    gene_symbol,
    entrez_id,
    protein_group = Protein.Group,
    protein_name = Protein.Names,
    protein_description = First.Protein.Description,
    protein_effect = drug_vs_DMSO_diff,
    protein_pvalue = drug_vs_DMSO_p.val,
    protein_padj = padj_BH,
    protein_qvalue = drug_vs_DMSO_p.adj
  )

# Add proteomics evidence to the multi-omics evidence table 
# Match RNA-seq and proteomics results using their
# standardized gene symbols and Entrez IDs
# Use left_join() to retain all genes from the RNA-seq table
# Genes without matching protein results receive NA
# na_matches = "never" prevents missing identifiers from being matched
evidence <- dplyr::left_join(
  evidence,
  protein_evidence,
  by = c("gene_symbol", "entrez_id"),
  na_matches = "never",
  relationship = "one-to-one"
)

# Import ChIP-seq results
# Import the integrated table generated during our previous
# ChIP-seq and RNA-seq integration analysis
chip_results <- read.delim(
  file.path(base_dir, "ChIPseq/Results/Integrated_table.tsv")
)

# Prepare ChIP-seq results for integration 
# Retain the Ensembl gene IDs and the four ChIP-seq scores
# Rename Gene to gene_id to match the RNA-seq identifiers
# Rename TF to E4F1_score to specify the transcription factor
chip_evidence <- chip_results |>
  dplyr::transmute(
    gene_id = Gene,
    E4F1_score = TF,
    H3K27ac_score = H3K27ac,
    H3K4me3_score = H3K4me3,
    H3K27me3_score = H3K27me3
  )

# Add ChIP-seq evidence to the multi-omics evidence table 
# Match genes using their unversioned Ensembl gene IDs
# Retain all genes from the RNA-seq integration universe
# Genes without matching ChIP-seq information receive NA
evidence <- dplyr::left_join(
  evidence,
  chip_evidence,
  by = "gene_id",
  na_matches = "never",
  relationship = "one-to-one"
)

# Define significance thresholds 
# Use the same thresholds as in our previous RNA-protein integration
alpha <- 0.05
rna_lfc_cutoff <- 1

# Standardise RNA-seq and proteomics direction labels 
# Classify genes based on the significance and direction
# of their RNA expression and protein abundance changes
# Distinguish unavailable results (NA) from
# results that do not pass our significance criteria (NS)
evidence <- evidence |>
  dplyr::mutate(
    
    # Classify RNA expression changes
    rna_direction = dplyr::case_when(
      is.na(rna_padj) | is.na(rna_log2FC) ~ "NA",
      
      rna_padj < alpha &
        rna_log2FC >= rna_lfc_cutoff ~ "UP",
      
      rna_padj < alpha &
        rna_log2FC <= -rna_lfc_cutoff ~ "DOWN",
      
      TRUE ~ "NS"
    ),
    
    # Classify protein abundance changes
    protein_direction = dplyr::case_when(
      is.na(protein_padj) | is.na(protein_effect) ~ "NA",
      
      protein_padj < alpha &
        protein_effect > 0 ~ "UP",
      
      protein_padj < alpha &
        protein_effect < 0 ~ "DOWN",
      
      TRUE ~ "NS"
    )
  )

# Classify E4F1 binding and histone modification evidence 
# Classify each gene based on its promoter-associated ChIP-seq scores
# A positive score indicates detected promoter-associated enrichment
# A zero score indicates that no promoter-overlapping peak was detected
# NA indicates unavailable evidence in the integrated table
evidence <- evidence |>
  dplyr::mutate(
    
    # Classify E4F1 binding
    E4F1_status = dplyr::case_when(
      is.na(E4F1_score) ~ "NA",
      E4F1_score > 0 ~ "DETECTED",
      TRUE ~ "NOT_DETECTED"
    ),
    
    # Classify H3K27ac enrichment
    H3K27ac_status = dplyr::case_when(
      is.na(H3K27ac_score) ~ "NA",
      H3K27ac_score > 0 ~ "DETECTED",
      TRUE ~ "NOT_DETECTED"
    ),
    
    # Classify H3K4me3 enrichment
    H3K4me3_status = dplyr::case_when(
      is.na(H3K4me3_score) ~ "NA",
      H3K4me3_score > 0 ~ "DETECTED",
      TRUE ~ "NOT_DETECTED"
    ),
    
    # Classify H3K27me3 enrichment
    H3K27me3_status = dplyr::case_when(
      is.na(H3K27me3_score) ~ "NA",
      H3K27me3_score > 0 ~ "DETECTED",
      TRUE ~ "NOT_DETECTED"
    )
  )

# Add data coverage columns 
# Record whether RNA statistical testing was performed
# and whether usable protein and ChIP-seq information is available
evidence <- evidence |>
  dplyr::mutate(
    rna_tested = !is.na(rna_pvalue),
    protein_measured = !is.na(protein_group),
    tfoi_measured = !is.na(E4F1_score),
    epi_measured = !is.na(H3K27ac_score) |
      !is.na(H3K4me3_score) |
      !is.na(H3K27me3_score)
  )



# 2. Summarize evidence from each omics layer
# Determine whether RNA and protein changes pass
# our previously defined significance criteria
# Determine whether E4F1 binding and histone modification
# peaks were detected in promoter regions
evidence <- evidence |>
  dplyr::mutate(
    
    # Significant RNA expression changes
    rna_significant = rna_direction %in% c("UP", "DOWN"),
    
    # Significant protein abundance changes
    protein_significant = protein_direction %in% c("UP", "DOWN"),
    
    # Detected E4F1 binding
    tfoi_detected = E4F1_status == "DETECTED",
    
    # Detected histone modifications associated with active chromatin
    epi_active = H3K27ac_status == "DETECTED" |
      H3K4me3_status == "DETECTED",
    
    # Detected histone modification associated with repressed chromatin
    epi_repressive = H3K27me3_status == "DETECTED",
    
    # Detection of at least one histone modification
    epi_detected = epi_active | epi_repressive
  )

# Classify RNA-protein concordance 
# Compare the significance and direction of RNA expression
# and protein abundance changes
# Concordant: both layers pass their significance criteria
# and change in the same direction
# Discordant: both layers pass their significance criteria
# but change in opposite directions
# Distinguish nonsignificant results from unavailable results
evidence <- evidence |>
  dplyr::mutate(
    rna_protein_class = dplyr::case_when(
      
      rna_significant & protein_significant &
        rna_direction == protein_direction ~ "Concordant",
      
      rna_significant & protein_significant &
        rna_direction != protein_direction ~ "Discordant",
      
      rna_significant &
        protein_direction == "NS" ~ "RNA only",
      
      rna_significant &
        protein_direction == "NA" ~ "RNA significant; protein unavailable",
      
      protein_significant &
        rna_direction == "NS" ~ "Protein only",
      
      protein_significant &
        rna_direction == "NA" ~ "Protein significant; RNA unavailable",
      
      rna_direction == "NS" &
        protein_direction == "NS" ~ "Neither significant",
      
      TRUE ~ "Insufficient evidence"
    )
  )

# Create multi-omics evidence-pattern classes 
# Combine RNA-protein classifications with
# E4F1 binding and histone modification evidence
# ChIP-seq evidence indicates detected promoter-associated
# enrichment, NOT significant changes following drug treatment
# Classify discordant genes first, regardless of
# their E4F1 binding and histone modification evidence
evidence <- evidence |>
  dplyr::mutate(
    evidence_pattern = dplyr::case_when(
      
      # Opposing significant RNA and protein changes
      rna_protein_class == "Discordant" ~ "Discordant",
      
      # Concordant RNA and protein changes with regulatory evidence
      rna_protein_class == "Concordant" &
        tfoi_detected & epi_detected ~
        "RNA + protein concordant; TFOI + Epi detected",
      
      rna_protein_class == "Concordant" &
        tfoi_detected ~
        "RNA + protein concordant; TFOI detected",
      
      rna_protein_class == "Concordant" &
        epi_detected ~
        "RNA + protein concordant; Epi detected",
      
      # Concordant RNA and protein changes without detected
      # E4F1 binding or histone modification evidence
      rna_protein_class == "Concordant" ~
        "RNA + protein concordant",
      
      # Significant RNA changes with or without regulatory evidence
      rna_significant &
        (tfoi_detected | epi_detected) ~
        "Epi/TFOI + RNA",
      
      rna_significant ~ "RNA only",
      
      # Significant protein changes with or without regulatory evidence
      protein_significant &
        (tfoi_detected | epi_detected) ~
        "Epi/TFOI + protein",
      
      protein_significant ~ "Protein only",
      
      # Regulatory features detected without significant
      # RNA or protein changes being established
      tfoi_detected & epi_detected ~
        "TFOI + Epi detected only",
      
      tfoi_detected ~ "TFOI detected only",
      
      epi_detected ~ "Epi detected only",
      
      # Neither RNA nor protein passes the significance criteria
      # and no regulatory features were detected
      rna_protein_class == "Neither significant" ~
        "Neither RNA nor protein significant",
      
      # Remaining cases with insufficient evidence
      TRUE ~ "Insufficient evidence"
    )
  )



# 3. Calculate the multi-omics evidence-count score 
# Assign one point for each supporting omics layer
# Assign one additional point for concordant RNA and protein changes
# Subtract one point for discordant RNA and protein changes
# E4F1 and histone modification evidence refers to detected
# promoter-associated enrichment, not differential enrichment
evidence <- evidence |>
  dplyr::mutate(
    evidence_score =
      as.integer(epi_detected) +
      as.integer(tfoi_detected) +
      as.integer(rna_significant) +
      as.integer(protein_significant) +
      as.integer(rna_protein_class == "Concordant") -
      as.integer(rna_protein_class == "Discordant")
  )



# 4. Export the multi-omics evidence table 
# Export the complete evidence table, retaining all RNA-seq genes
# Include both significant and nonsignificant results,
# as well as unavailable evidence
write.table(
  evidence,
  file = file.path(results_dir, "multiomics_evidence_table.tsv"),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)



# 5. Select 30 candidate genes for functional follow-up 
# Retain genes with accepted gene identities
# Require significant RNA or protein changes
# Exclude genes with opposing significant RNA and protein changes
# Rank genes by decreasing evidence score
# Prioritise concordant RNA and protein changes when scores are equal
# Use adjusted p-values to resolve remaining ties
candidate_genes <- evidence |>
  dplyr::filter(
    !is.na(gene_symbol),
    !is.na(entrez_id),
    rna_significant | protein_significant,
    rna_protein_class != "Discordant"
  ) |>
  dplyr::arrange(
    desc(evidence_score),
    desc(rna_protein_class == "Concordant"),
    rna_padj,
    protein_padj,
    gene_id
  ) |>
  dplyr::slice_head(n = 30)

# Display the selected candidate genes 
# Display the most important information for the selected genes
candidate_genes |>
  dplyr::select(
    gene_symbol,
    rna_log2FC,
    protein_effect,
    rna_direction,
    protein_direction,
    E4F1_status,
    epi_active,
    epi_repressive,
    evidence_score
  ) |>
  print()

# Save the complete evidence for the 30 selected genes
write.table(
  candidate_genes,
  file = file.path(results_dir, "candidate_genes_top30.tsv"),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)



# EXERCISE 2
# 1 Import DepMap model metadata 
# Import the metadata containing cell line names,
# DepMap model IDs and biological characteristics
depmap_models <- read.csv(
  file.path(files_dir, "Model.csv")
)

# Select cell lines of interest 
# Specify the cell lines using their names without
# spaces or special characters
selected_cell_lines <- c(
  "K562",
  "HEL",
  "MV411",
  "MOLM13",
  "THP1",
  "OCIAML3"
)

# Retain the selected cell lines and their relevant metadata
model_metadata <- depmap_models |>
  dplyr::filter(
    StrippedCellLineName %in% selected_cell_lines
  ) |>
  dplyr::select(
    ModelID,
    CellLineName,
    StrippedCellLineName,
    OncotreeLineage,
    OncotreePrimaryDisease,
    OncotreeSubtype
  )

# Display the metadata for the selected cell lines
print(model_metadata)

# Export the selected cell line metadata 
write.table(
  model_metadata,
  file = file.path(results_dir, "model_metadata.tsv"),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)



# 2. Define genes of interest for DepMap analysis
# Include the 30 selected candidate genes and E4F1
genes_of_interest <- unique(
  c(candidate_genes$gene_symbol, "E4F1")
)

# Obtain the Entrez IDs of the candidate genes
# These will be used to match genes in the DepMap datasets
candidate_entrez_ids <- as.character(candidate_genes$entrez_id)
print(genes_of_interest)



# 3. Create a function for importing selected DepMap columns 
read_depmap_subset <- function(file_path) {
  
  # Read only the column names without importing the data
  column_names <- names(
    data.table::fread(
      file_path,
      nrows = 0,
      header = TRUE
    )
  )
  
  # Exclude the first column, which contains model IDs
  gene_columns <- column_names[-1]
  
  # Extract Entrez IDs from gene column names
  entrez_ids <- sub(
    ".*\\(([0-9]+)\\)$",
    "\\1",
    gene_columns
  )
  
  # Extract gene symbols from gene column names
  gene_symbols <- sub(
    " \\([0-9]+\\)$",
    "",
    gene_columns
  )
  
  # Identify columns corresponding to candidate genes and E4F1
  selected_columns <- gene_columns[
    entrez_ids %in% candidate_entrez_ids |
      gene_symbols == "E4F1"
  ]
  
  # Import only the model ID column and selected gene columns
  depmap_subset <- data.table::fread(
    file_path,
    select = c(column_names[1], selected_columns),
    header = TRUE,
    data.table = FALSE
  )
  
  # Rename the first column to match the model metadata
  names(depmap_subset)[1] <- "ModelID"
  
  # Return the imported data frame
  return(depmap_subset)
}

# Import CRISPR gene-effect data 
depmap_gene_effect <- read_depmap_subset(
  file.path(files_dir, "CRISPRGeneEffect.csv")
)

# Import CRISPR dependency probability data 
depmap_gene_dependency <- read_depmap_subset(
  file.path(files_dir, "CRISPRGeneDependency.csv")
)

# Display the dimensions of the imported data frames
dim(depmap_gene_effect)
dim(depmap_gene_dependency)

# Display the imported column names
colnames(depmap_gene_effect)
colnames(depmap_gene_dependency)



# 4. Create a gene reference table 
# Retain gene symbols and Entrez IDs of the candidate genes
# Add E4F1 to the table
depmap_genes <- candidate_genes |>
  dplyr::transmute(
    gene_symbol,
    entrez_id = as.character(entrez_id)
  ) |>
  dplyr::bind_rows(
    data.frame(
      gene_symbol = "E4F1",
      entrez_id = "1877"
    )
  )



# 5. Convert DepMap datasets to long format
# Convert gene-effect data from wide to long format
# Extract Entrez IDs from the original gene column names
depmap_effect_long <- depmap_gene_effect |>
  tidyr::pivot_longer(
    cols = -ModelID,
    names_to = "entrez_id",
    names_pattern = ".*\\(([0-9]+)\\)$",
    values_to = "gene_effect"
  )

# Convert dependency probability data from wide to long format
depmap_dependency_long <- depmap_gene_dependency |>
  tidyr::pivot_longer(
    cols = -ModelID,
    names_to = "entrez_id",
    names_pattern = ".*\\(([0-9]+)\\)$",
    values_to = "dependency_probability"
  )



# 6. Combine DepMap gene-effect and dependency probability data 
# Match measurements using both the DepMap model ID
# and the Entrez gene ID
# Retain measurements even if one of the two metrics
# is unavailable
depmap_all_models <- dplyr::full_join(
  depmap_effect_long,
  depmap_dependency_long,
  by = c("ModelID", "entrez_id"),
  relationship = "one-to-one"
)



# 7. Extract dependency evidence for selected cell lines
# Create all possible combinations of our six selected
# cell models and 31 genes of interest
depmap_selected <- tidyr::expand_grid(
  ModelID = model_metadata$ModelID,
  entrez_id = depmap_genes$entrez_id
) |>
  
  # Add gene symbols
  dplyr::left_join(
    depmap_genes,
    by = "entrez_id"
  ) |>
  
  # Add cell line names
  dplyr::left_join(
    model_metadata |>
      dplyr::select(ModelID, CellLineName),
    by = "ModelID"
  ) |>
  
  # Add gene-effect scores and dependency probabilities
  dplyr::left_join(
    depmap_all_models,
    by = c("ModelID", "entrez_id"),
    relationship = "one-to-one"
  ) |>
  
  # Reorganize the columns
  dplyr::select(
    gene_symbol,
    entrez_id,
    CellLineName,
    ModelID,
    gene_effect,
    dependency_probability
  )



# 8. Extract K562 dependency evidence
# Retain dependency evidence for the experimental model
# Rename the columns to indicate that the values refer to K562
depmap_k562 <- depmap_selected |>
  dplyr::filter(ModelID == "ACH-000551") |>
  dplyr::select(
    gene_symbol,
    entrez_id,
    k562_gene_effect = gene_effect,
    k562_dependency_probability = dependency_probability
  )



# 9. Calculate the selected-context median
# Group the results by gene
# Calculate the median gene-effect score across
# the six selected cell lines
depmap_context <- depmap_selected |>
  dplyr::group_by(entrez_id) |>
  dplyr::summarise(
    context_median = median(gene_effect, na.rm = TRUE),
    .groups = "drop"
  )



# 10. Calculate the all-model median 
# Group the results by gene
# Calculate the median gene-effect score across
# all available cell models
depmap_global <- depmap_all_models |>
  dplyr::group_by(entrez_id) |>
  dplyr::summarise(
    all_model_median = median(gene_effect, na.rm = TRUE),
    .groups = "drop"
  )



# 11. Combine DepMap dependency statistics
# Use the K562 table as the starting point
# Retain all 31 genes, including HBG2
# Add the selected-context and all-model median gene-effect scores
depmap_summary <- depmap_k562 |>
  dplyr::left_join(
    depmap_context,
    by = "entrez_id"
  ) |>
  dplyr::left_join(
    depmap_global,
    by = "entrez_id"
  )

# Display the combined dependency statistics
print(depmap_summary, n = 31)



# 12. Visualise gene effects and dependency probabilities 
# Install patchwork if it is not already installed
# install.packages("patchwork")

library(patchwork)

# Add gene symbols to the all-model dependency data
depmap_plot_data <- depmap_all_models |>
  dplyr::inner_join(
    depmap_genes,
    by = "entrez_id"
  )

# Distinguish K562 from the other selected cell lines
depmap_selected_plot <- depmap_selected |>
  dplyr::mutate(
    model_group = dplyr::if_else(
      ModelID == "ACH-000551",
      "K562",
      "Other selected models"
    )
  )

# Define colours for the selected cell lines
model_colours <- c(
  "K562" = "red3",
  "Other selected models" = "steelblue"
)

# Define a common appearance for both panels
depmap_theme <- ggplot2::theme_bw() +
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = 12),
    axis.text = ggplot2::element_text(size = 10),
    plot.tag = ggplot2::element_text(
      size = 14,
      face = "bold"
    )
  )


# Panel A: Gene-effect scores 
depmap_effect_plot <- ggplot2::ggplot(
  depmap_plot_data,
  ggplot2::aes(x = gene_effect, y = gene_symbol)
) +
  
  # Add reference lines for gene-effect scores
  ggplot2::geom_vline(
    xintercept = c(-1, -0.5, 0),
    linetype = "dashed",
    colour = "grey50"
  ) +
  
  # Display gene-effect distributions across all cell lines
  ggplot2::geom_boxplot(
    orientation = "y",
    fill = "grey85",
    outlier.size = 0.5,
    na.rm = TRUE
  ) +
  
  # Highlight the six selected cell lines
  ggplot2::geom_point(
    data = depmap_selected_plot,
    ggplot2::aes(colour = model_group),
    position = ggplot2::position_jitter(
      width = 0,
      height = 0.18,
      seed = 42
    ),
    size = 2,
    na.rm = TRUE
  ) +
  
  ggplot2::scale_colour_manual(
    values = model_colours
  ) +
  
  ggplot2::labs(
    x = "Chronos gene effect score",
    y = "Gene",
    colour = "Cell line"
  ) +
  
  depmap_theme


# Panel B: Dependency probabilities 
depmap_probability_plot <- ggplot2::ggplot(
  depmap_plot_data,
  ggplot2::aes(x = dependency_probability, y = gene_symbol)
) +
  
  # Display dependency probability distributions
  # across all cell lines
  ggplot2::geom_boxplot(
    orientation = "y",
    fill = "grey85",
    outlier.size = 0.5,
    na.rm = TRUE
  ) +
  
  # Highlight the six selected cell lines
  ggplot2::geom_point(
    data = depmap_selected_plot,
    ggplot2::aes(colour = model_group),
    position = ggplot2::position_jitter(
      width = 0,
      height = 0.18,
      seed = 42
    ),
    size = 2,
    na.rm = TRUE
  ) +
  
  ggplot2::scale_colour_manual(
    values = model_colours
  ) +
  
  # Display the full range of dependency probabilities
  ggplot2::scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25)
  ) +
  
  ggplot2::labs(
    x = "Dependency probability",
    y = NULL,
    colour = "Cell line"
  ) +
  
  depmap_theme +
  
  # Remove repeated gene names from the second panel
  ggplot2::theme(
    axis.text.y = ggplot2::element_blank(),
    axis.ticks.y = ggplot2::element_blank()
  )

# Combine panels A and B 
# Display both panels side by side
# Use panel labels instead of figure titles
# Collect the legends into one shared legend
depmap_distribution_plot <- (
  depmap_effect_plot + depmap_probability_plot +
    patchwork::plot_layout(
      ncol = 2,
      guides = "collect"
    ) +
    patchwork::plot_annotation(
      tag_levels = "A"
    )
) &
  ggplot2::theme(
    legend.position = "bottom"
  )

# Display the combined plot
print(depmap_distribution_plot)

# Save the combined plot
ggplot2::ggsave(
  filename = file.path(
    plots_dir,
    "depmap_gene_effect_and_probability.pdf"
  ),
  plot = depmap_distribution_plot,
  width = 12,
  height = 11
)



# 13. Define dependency-strength classification rules 
# Classify dependency evidence using gene-effect scores
# and dependency probabilities according to section 5.3
# of the manual
# The manual does not specify numerical probability thresholds,
# so we define:
# High probability: >= 0.90
# Intermediate probability: >= 0.50 and < 0.90
# Low probability: < 0.50
classify_dependency <- function(effect, probability) {
  
  dplyr::case_when(
    
    is.na(effect) | is.na(probability) ~ "Unavailable",
    
    effect <= -1 |
      probability >= 0.90 ~ "Strong in selected model",
    
    effect <= -0.5 |
      probability >= 0.50 ~ "Moderate in selected model",
    
    effect > -0.5 &
      probability < 0.50 ~ "Weak/not evident",
    
    TRUE ~ "Unavailable"
  )
}



# 14. Classify dependency strength
# Classify dependency strength for each gene
# in each of the six selected cell lines
depmap_selected <- depmap_selected |>
  dplyr::mutate(
    dependency_class = classify_dependency(
      gene_effect,
      dependency_probability
    )
  )

# Add the K562 dependency classification
# to the gene-level summary table
depmap_summary <- depmap_summary |>
  dplyr::mutate(
    k562_dependency_class = classify_dependency(
      k562_gene_effect,
      k562_dependency_probability
    )
  )



# 15. Summarize dependency distributions across all models 
# Calculate the number and fraction of models showing
# strong gene effects (<= -1) and the fraction showing
# weak gene effects (> -0.5)
# Exclude missing gene-effect measurements
depmap_selectivity <- depmap_all_models |>
  dplyr::group_by(entrez_id) |>
  dplyr::summarise(
    
    # Number of models with available measurements
    n_measured = sum(!is.na(gene_effect)),
    
    # Number of models showing a strong gene effect
    n_strong = sum(gene_effect <= -1, na.rm = TRUE),
    
    # Fraction of models showing a strong gene effect
    fraction_strong = mean(gene_effect <= -1, na.rm = TRUE),
    
    # Fraction of models showing a weak gene effect
    fraction_weak = mean(gene_effect > -0.5, na.rm = TRUE),
    
    .groups = "drop"
  )



# 16. Classify dependency selectivity 
# The manual provides qualitative definitions of common
# essential genes and selective dependencies but does not
# specify numerical thresholds
# We define the following criteria:
# Common essential:
# Strong gene effect in at least 90% of measured models
# Selective dependency:
# Strong gene effect in at least 3 models AND
# weak gene effect in at least 25% of measured models
# Not established:
# Neither classification criterion is satisfied
# Unavailable:
# No available gene-effect measurements

# Define selectivity thresholds
common_essential_cutoff <- 0.90
selective_min_strong <- 3
selective_weak_cutoff <- 0.25

# Add dependency distribution statistics to the gene reference
# table, retaining genes with unavailable evidence
depmap_selectivity <- depmap_genes |>
  dplyr::left_join(
    depmap_selectivity,
    by = "entrez_id"
  ) |>
  dplyr::mutate(
    selectivity_class = dplyr::case_when(
      
      is.na(n_measured) |
        n_measured == 0 ~ "Unavailable",
      
      fraction_strong >= common_essential_cutoff ~
        "Common essential",
      
      n_strong >= selective_min_strong &
        fraction_weak >= selective_weak_cutoff ~
        "Selective dependency",
      
      TRUE ~ "Not established"
    )
  )



# 17. Combine multi-omics and DepMap evidence
# Extract multi-omics evidence patterns for the genes of interest
# from the complete evidence table to include E4F1
multiomics_annotations <- evidence |>
  dplyr::transmute(
    entrez_id = as.character(entrez_id),
    evidence_pattern
  ) |>
  dplyr::filter(
    entrez_id %in% depmap_genes$entrez_id
  )



# Combine multi-omics evidence patterns, dependency measurements,
# dependency-strength classifications and selectivity classifications
depmap_comparison <- depmap_summary |>
  
  dplyr::left_join(
    multiomics_annotations,
    by = "entrez_id",
    relationship = "one-to-one"
  ) |>
  
  dplyr::left_join(
    depmap_selectivity |>
      dplyr::select(
        entrez_id,
        selectivity_class
      ),
    by = "entrez_id",
    relationship = "one-to-one"
  )



# 18. Add interpretation caveats 
# Describe limitations associated with the dependency evidence
# Distinguish selective dependency across cancer models
# from strong dependency in our experimental model (K562)
depmap_comparison <- depmap_comparison |>
  dplyr::mutate(
    caveat = dplyr::case_when(
      
      k562_dependency_class == "Unavailable" ~
        "K562 dependency evidence unavailable",
      
      selectivity_class == "Unavailable" ~
        "Selectivity evidence unavailable",
      
      gene_symbol == "GFI1B" ~
        "Strong gene effect in HEL only; weak dependency in K562",
      
      gene_symbol == "UROD" ~
        "Strong dependency in all five selected AML models; weak dependency in K562",
      
      selectivity_class == "Common essential" ~
        "Widespread dependency; limited selectivity",
      
      selectivity_class == "Selective dependency" &
        k562_dependency_class != "Strong in selected model" ~
        "Selective across cancer models but not strongly dependent in K562",
      
      selectivity_class == "Selective dependency" &
        k562_dependency_class == "Strong in selected model" ~
        "Potential selective vulnerability in K562; requires validation",
      
      TRUE ~
        "Neither common essentiality nor selectivity established under our criteria"
    )
  ) |>
  
  # Retain and organise the columns required for the comparison
  dplyr::select(
    gene_symbol,
    entrez_id,
    evidence_pattern,
    k562_gene_effect,
    k562_dependency_probability,
    k562_dependency_class,
    context_median,
    all_model_median,
    selectivity_class,
    caveat
  )



# 19. Export DepMap results 
# Export the gene-level comparison table
write.table(
  depmap_comparison,
  file = file.path(
    results_dir,
    "depmap_candidate_comparison.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

# Export individual dependency results
# across the six selected cell lines
write.table(
  depmap_selected,
  file = file.path(
    results_dir,
    "depmap_selected_models.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)



# EXERCISE 3
# 1. Define relevant biological pathways 
# Select two biologically relevant pathways
# using Gene Ontology Biological Process terms
# GO:0006783 - Haem biosynthetic process
# GO:0009165 - Nucleotide biosynthetic process
relevant_go_terms <- c(
  "GO:0006783",
  "GO:0009165"
)

# Retrieve Entrez IDs of genes associated with these GO terms
# Use GOALL to include direct annotations and annotations
# propagated through the GO hierarchy
pathway_genes <- AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = relevant_go_terms,
  keytype = "GOALL",
  columns = "ENTREZID"
) |>
  dplyr::select(
    GOALL,
    ENTREZID
  ) |>
  dplyr::filter(
    !is.na(ENTREZID)
  ) |>
  dplyr::distinct()



# 2. Combine candidate genes with DepMap evidence 
# Retain the 30 shortlisted candidate genes
# Add dependency-strength and selectivity classifications
# together with the original DepMap measurements
# Convert Entrez IDs to character values before joining
priority_table <- candidate_genes |>
  dplyr::mutate(
    entrez_id = as.character(entrez_id)
  ) |>
  dplyr::left_join(
    depmap_comparison |>
      dplyr::select(
        entrez_id,
        k562_gene_effect,
        k562_dependency_probability,
        k562_dependency_class,
        context_median,
        all_model_median,
        selectivity_class,
        caveat
      ),
    by = "entrez_id",
    relationship = "one-to-one"
  )



# 3. Calculate individual prioritisation score components 
# Assign points according to section 6 of the manual
priority_table <- priority_table |>
  dplyr::mutate(
    
    # Epigenomic support: 0 or 1 point
    epi_points = as.integer(epi_detected),
    
    # E4F1 binding support: 0 or 1 point
    tfoi_points = as.integer(tfoi_detected),
    
    # RNA support: 0 or 1 point
    rna_points = as.integer(rna_significant),
    
    # Protein support: 0 or 1 point
    protein_points = as.integer(protein_significant),
    
    # RNA-protein concordance: 0 or 1 point
    concordance_points = as.integer(
      rna_protein_class == "Concordant"
    ),
    
    # Dependency strength in K562: 0, 1 or 2 points
    # Unavailable evidence receives no positive points
    dependency_strength = dplyr::case_when(
      
      k562_dependency_class == "Strong in selected model" ~ 2L,
      
      k562_dependency_class == "Moderate in selected model" ~ 1L,
      
      TRUE ~ 0L
    ),
    
    # Selectivity: 0 or 1 point
    # Require overall selectivity and strong dependency in K562
    selectivity_points = as.integer(
      selectivity_class == "Selective dependency" &
        k562_dependency_class == "Strong in selected model"
    ),
    
    # Biological pathway relevance: 0 or 1 point
    # Award one point if the gene belongs to either pathway
    pathway_relevance = as.integer(
      entrez_id %in% pathway_genes$ENTREZID
    ),
    
    # Ambiguity penalty: 0 or -1 point
    # Penalise contradictory significant RNA and protein changes
    # Ambiguous gene mappings were not retained as separate
    # classifications in our earlier analysis
    ambiguity_penalty = dplyr::if_else(
      rna_protein_class == "Discordant",
      -1L,
      0L
    )
  )



# 23. Calculate the final prioritisation score
# Sum the individual score components
# Add the ambiguity penalty because it is already negative
# Rank genes by decreasing prioritisation score
# Retain the previous candidate order when scores are identical
priority_table <- priority_table |>
  dplyr::mutate(
    priority_score =
      epi_points +
      tfoi_points +
      rna_points +
      protein_points +
      concordance_points +
      dependency_strength +
      selectivity_points +
      pathway_relevance +
      ambiguity_penalty
  ) |>
  dplyr::arrange(
    desc(priority_score)
  )



# 4. Display the prioritised candidate genes 
priority_table |>
  dplyr::select(
    gene_symbol,
    evidence_score,
    dependency_strength,
    selectivity_points,
    pathway_relevance,
    ambiguity_penalty,
    priority_score
  ) |>
  print()


# 5. Export the prioritised candidate genes 
# Retain the original multi-omics evidence,
# DepMap evidence and individual score components
write.table(
  priority_table,
  file = file.path(
    results_dir,
    "prioritised_candidate_genes.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)



# EXERCISE 4
# 1. Define metabolic pathways and retrieve pathway genes 
# Select three metabolic pathways for investigation
# GO:0006096 - Glycolytic process
# GO:0006783 - Haem biosynthetic process
# GO:0009165 - Nucleotide biosynthetic process
metabolic_go_terms <- c(
  "GO:0006096",
  "GO:0006783",
  "GO:0009165"
)

# Retrieve Entrez IDs of genes associated with
# the selected metabolic pathways
# GOALL includes direct annotations and annotations
# propagated through the GO hierarchy
metabolic_pathway_genes <- AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = metabolic_go_terms,
  keytype = "GOALL",
  columns = "ENTREZID"
) |>
  dplyr::select(
    GOALL,
    ENTREZID
  ) |>
  dplyr::filter(
    !is.na(ENTREZID)
  ) |>
  dplyr::distinct()



# 2. Identify enzymes and transporters 
# Identify genes encoding enzymes and transporters
# among the genes belonging to the selected pathways
# GO:0003824 - Catalytic activity
# GO:0005215 - Transporter activity
metabolic_gene_ids <- AnnotationDbi::select(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = unique(metabolic_pathway_genes$ENTREZID),
  keytype = "ENTREZID",
  columns = "GOALL"
) |>
  dplyr::filter(
    GOALL %in% c("GO:0003824", "GO:0005215")
  ) |>
  dplyr::pull(ENTREZID) |>
  unique()



# 3. Extract multi-omics evidence for metabolic genes 
# Retain enzymes and transporters belonging to
# the three selected metabolic pathways
metabolic_evidence <- metabolic_pathway_genes |>
  dplyr::filter(
    ENTREZID %in% metabolic_gene_ids
  ) |>
  
  # Replace GO identifiers with pathway names
  dplyr::transmute(
    entrez_id = as.character(ENTREZID),
    
    pathway = dplyr::case_when(
      GOALL == "GO:0006096" ~ "Glycolysis",
      GOALL == "GO:0006783" ~ "Haem biosynthesis",
      GOALL == "GO:0009165" ~ "Nucleotide biosynthesis"
    )
  ) |>
  
  # Add RNA, protein and ChIP-seq evidence
  # from the complete multi-omics evidence table
  dplyr::inner_join(
    evidence |>
      dplyr::mutate(
        entrez_id = as.character(entrez_id)
      ) |>
      dplyr::filter(
        entrez_id %in% metabolic_gene_ids
      ) |>
      
      # Retain unambiguous gene identities
      # to avoid counting the same gene multiple times
      dplyr::group_by(entrez_id) |>
      dplyr::filter(dplyr::n() == 1) |>
      dplyr::ungroup(),
    
    by = "entrez_id",
    relationship = "many-to-one"
  )



# 4. Retrieve DepMap measurements for metabolic genes
# Extract unique Entrez IDs of metabolic genes
metabolic_entrez_ids <- unique(
  as.character(metabolic_evidence$entrez_id)
)

# Use the same six cell lines as in Exercise 2
metabolic_models <- c(
  "ACH-000551" = "K562",
  "ACH-000004" = "HEL",
  "ACH-000045" = "MV4-11",
  "ACH-000362" = "MOLM-13",
  "ACH-000146" = "THP-1",
  "ACH-000336" = "OCI-AML3"
)

# Define a function to retrieve DepMap measurements
# for metabolic genes in the selected cell lines
read_metabolic_depmap <- function(file, metric) {
  
  # Read the column names of the DepMap file
  headers <- names(
    data.table::fread(file, nrows = 0)
  )
  
  # Extract Entrez IDs from gene column names
  # DepMap gene columns follow the format "GENE (Entrez ID)"
  entrez_ids <- sub(
    ".*\\(([0-9]+)\\)$",
    "\\1",
    headers
  )
  
  # Identify columns corresponding to metabolic genes
  selected_columns <- which(
    entrez_ids %in% metabolic_entrez_ids
  )
  
  # Import only the model ID column and relevant gene columns
  depmap_subset <- data.table::fread(
    file,
    select = c(1, selected_columns)
  )
  
  # Name the first column ModelID
  names(depmap_subset)[1] <- "ModelID"
  
  # Retain the six selected cell lines
  depmap_subset |>
    dplyr::filter(
      ModelID %in% names(metabolic_models)
    ) |>
    
    # Convert from wide to long format
    # Retain Entrez IDs as gene identifiers
    tidyr::pivot_longer(
      cols = -ModelID,
      names_to = "entrez_id",
      names_pattern = ".*\\(([0-9]+)\\)$",
      values_to = metric
    )
}

# Retrieve gene effect scores
metabolic_effect <- read_metabolic_depmap(
  file.path(files_dir, "CRISPRGeneEffect.csv"),
  metric = "gene_effect"
)

# Retrieve dependency probabilities
metabolic_probability <- read_metabolic_depmap(
  file.path(files_dir, "CRISPRGeneDependency.csv"),
  metric = "dependency_probability"
)



# 5. Combine and classify metabolic dependencies 
# Extract metabolic pathway membership and gene identifiers
metabolic_depmap <- metabolic_evidence |>
  dplyr::select(
    pathway,
    gene_symbol,
    entrez_id
  ) |>
  dplyr::distinct() |>
  
  # Generate all gene-cell line combinations
  # Retain genes even if DepMap measurements are unavailable
  tidyr::crossing(
    ModelID = names(metabolic_models)
  ) |>
  
  # Add gene effect scores
  dplyr::left_join(
    metabolic_effect,
    by = c("ModelID", "entrez_id"),
    relationship = "many-to-one"
  ) |>
  
  # Add dependency probabilities
  dplyr::left_join(
    metabolic_probability,
    by = c("ModelID", "entrez_id"),
    relationship = "many-to-one"
  ) |>
  
  # Add cell line names and classify dependencies
  # using the function defined in Exercise 2
  dplyr::mutate(
    cell_line = unname(metabolic_models[ModelID]),
    
    dependency_class = classify_dependency(
      gene_effect,
      dependency_probability
    )
  )



# 6. Summarise metabolic pathway evidence 
# Summarise RNA and protein expression changes,
# RNA-protein concordance and regulatory evidence
# separately for each metabolic pathway
metabolic_summary <- metabolic_evidence |>
  dplyr::group_by(pathway) |>
  dplyr::summarise(
    
    # Number of genes represented in the pathway
    total_genes = dplyr::n(),
    
    # Significant RNA expression changes
    rna_up = sum(rna_direction == "UP"),
    rna_down = sum(rna_direction == "DOWN"),
    
    # Significant protein abundance changes
    protein_up = sum(protein_direction == "UP"),
    protein_down = sum(protein_direction == "DOWN"),
    
    # Concordant increases in RNA and protein
    concordant_up = sum(
      rna_direction == "UP" &
        protein_direction == "UP"
    ),
    
    # Concordant decreases in RNA and protein
    concordant_down = sum(
      rna_direction == "DOWN" &
        protein_direction == "DOWN"
    ),
    
    # Significant changes in opposite directions
    discordant = sum(
      rna_protein_class == "Discordant"
    ),
    
    # Concordant genes with detected histone modifications
    concordant_epi = sum(
      rna_protein_class == "Concordant" &
        epi_detected,
      na.rm = TRUE
    ),
    
    # Concordant genes with detected E4F1 binding
    concordant_tfoi = sum(
      rna_protein_class == "Concordant" &
        tfoi_detected,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) |>
  
  # Add pathway-level DepMap dependency evidence
  dplyr::left_join(
    metabolic_depmap |>
      dplyr::group_by(pathway) |>
      dplyr::summarise(
        
        # Count genes with available dependency evidence in K562
        depmap_assessed = sum(
          cell_line == "K562" &
            dependency_class != "Unavailable"
        ),
        
        # Count genes showing strong dependency in K562
        strong_dependencies = sum(
          cell_line == "K562" &
            dependency_class == "Strong in selected model"
        ),
        
        # Identify genes showing strong dependency in K562
        strong_k562_genes = paste(
          sort(unique(gene_symbol[
            cell_line == "K562" &
              dependency_class == "Strong in selected model"
          ])),
          collapse = ", "
        ),
        
        # Count unique genes assessed in at least one AML model
        aml_assessed = dplyr::n_distinct(
          entrez_id[
            cell_line != "K562" &
              dependency_class != "Unavailable"
          ]
        ),
        
        # Identify genes showing strong dependency
        # in at least one of the selected AML models
        strong_aml_genes = paste(
          sort(unique(gene_symbol[
            cell_line != "K562" &
              dependency_class == "Strong in selected model"
          ])),
          collapse = ", "
        ),
        
        .groups = "drop"
      ),
    
    by = "pathway",
    relationship = "one-to-one"
  )


# Display the pathway-level results
print(metabolic_summary, width = Inf)



# 7. Add overall metabolic hypotheses 
# Formulate metabolic hypotheses based on the biological
# functions of concordantly regulated genes
metabolic_summary <- metabolic_summary |>
  dplyr::mutate(
    overall_hypothesis = dplyr::case_when(
      
      pathway == "Glycolysis" ~
        "Increased BPGM, PKLR and SLC4A1 expression may reflect erythroid-associated 
      adaptations of glucose metabolism, including increased 2,3-BPG production",
      
      pathway == "Haem biosynthesis" ~
        "Coordinated upregulation of haem biosynthesis enzymes may increase 
      haem production to support haemoglobin synthesis during erythroid 
      differentiation",
      
      pathway == "Nucleotide biosynthesis" ~
        "Increased PRPS2 and RRM2 expression may increase deoxyribonucleotide 
      biosynthetic capacity, potentially increasing nucleotide availability for 
      DNA synthesis and repair"
    )
  )



# 8. Export the final metabolic pathway summary 
# Export the pathway-level summary containing RNA and
# protein expression changes, RNA-protein concordance,
# regulatory evidence, DepMap dependencies and
# metabolic hypotheses
write.table(
  metabolic_summary,
  file = file.path(
    results_dir,
    "metabolic_pathway_summary.tsv"
  ),
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)
