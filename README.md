# Multi-omics analysis of K562 cells

This repository contains the scripts used to investigate the effects of a novel drug treatment on K562 cells.

## Scripts

- `STARsolo_alignment.sh`- Alignment of BRB-seq reads and generation of UMI count matrices using STARsolo.
- `DGEA.R` – Differential gene expression analysis using DESeq2.
- `MACS2_settings.sh` - MACS2 peak-calling commands used by seq2science for the three histone ChIP-seq datasets.
- `RNA_seq_ChIP_seq_integration.R` – Integration of ChIP-seq and RNA-seq data to investigate associations between E4F1 binding, histone modifications and gene expression.
- `Proteomics_analysis.R` – Differential protein abundance analysis, functional enrichment analysis and integration of RNA-seq and proteomics data.
- `multiomics_integration.R` – Integration of transcriptomic, proteomic and epigenomic data, candidate gene selection, metabolic pathway analysis and DepMap dependency analysis.
- `PBMC68k_scRNAseq.ipynb` – Single-cell RNA-seq analysis of the 68k PBMC dataset, including preprocessing, clustering, cell type annotation and analysis of E4F1 and candidate gene expression.
## Software

Analyses were performed using R, Python and Bash.
