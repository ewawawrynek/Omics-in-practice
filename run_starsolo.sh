
#!/usr/bin/env bash
set -euo pipefail

# Run from the BRB-seq project directory.
GENOME_DIR="/scratch/Omics_in_practice/genomes/GRCh38/index/star"

mkdir -p results/starsolo

STAR \
  --runMode alignReads \
  --outSAMmapqUnique 60 \
  --runThreadN 8 \
  --outSAMunmapped Within \
  --soloStrand Forward \
  --quantMode GeneCounts \
  --outBAMsortingThreadN 8 \
  --genomeDir "$GENOME_DIR" \
  --soloType CB_UMI_Simple \
  --soloCBstart 1 \
  --soloCBlen 14 \
  --soloUMIstart 15 \
  --soloUMIlen 14 \
  --soloUMIdedup NoDedup 1MM_Directional \
  --soloCellFilter None \
  --soloCBwhitelist /scratch/Omics_in_practice/data/BRBseq/barcodes.txt \
  --soloBarcodeReadLength 0 \
  --soloFeatures Gene \
  --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
  --outFilterMultimapNmax 1 \
  --readFilesCommand zcat \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix results/starsolo/ \
  --readFilesIn fastq/Omics_BRBseq_MQ_UDI_1_R2.fastq.gz fastq/Omics_BRBseq_MQ_UDI_1_R1.fastq.gz
