#!/usr/bin/env bash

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
