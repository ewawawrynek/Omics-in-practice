#!/usr/bin/env bash

# MACS2 peak calling performed through seq2science
# Narrow-peak calling (default MACS2 mode)
# Q-value cutoff: 0.05 (MACS2 default)

# H3K27ac
macs2 callpeak \
  --bdg \
  -t /scratch/ewawrynek/seq2science_student_project/results/final_bam/GRCh38-SRR094334.samtools-coordinate.bam \
  --outdir /scratch/ewawrynek/seq2science_student_project/results/macs2/ \
  -n GRCh38-SRR094334 \
  --shift -100 \
  --extsize 200 \
  --nomodel \
  --keep-dup 1 \
  --buffer-size 10000 \
  -g 2687508894 \
  -f BAM

# H3K4me3
macs2 callpeak \
  --bdg \
  -t /scratch/ewawrynek/seq2science_student_project/results/final_bam/GRCh38-SRR094345.samtools-coordinate.bam \
  --outdir /scratch/ewawrynek/seq2science_student_project/results/macs2/ \
  -n GRCh38-SRR094345 \
  --shift -100 \
  --extsize 200 \
  --nomodel \
  --keep-dup 1 \
  --buffer-size 10000 \
  -g 2568933989 \
  -f BAM

# H3K27me3
macs2 callpeak \
  --bdg \
  -t /scratch/ewawrynek/seq2science_student_project/results/final_bam/GRCh38-SRR094336.samtools-coordinate.bam \
  --outdir /scratch/ewawrynek/seq2science_student_project/results/macs2/ \
  -n GRCh38-SRR094336 \
  --shift -100 \
  --extsize 200 \
  --nomodel \
  --keep-dup 1 \
  --buffer-size 10000 \
  -g 2696435452 \
  -f BAM

# Exploratory broad-peak calling was also performed for H3K27me3.
# The broad-peak results were not used for downstream integration.
