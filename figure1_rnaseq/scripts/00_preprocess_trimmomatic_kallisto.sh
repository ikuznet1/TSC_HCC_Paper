#!/usr/bin/env bash
# ==============================================================================
# 00_preprocess_trimmomatic_kallisto.sh
# Upstream FASTQ trimming (Trimmomatic 0.39) and pseudo-alignment (Kallisto)
# for the 20-mouse liver bulk RNA-seq cohort (WT, Tsc1^LKO, Tfe3^-/Y, dKO; n=5).
#
# Raw FASTQ files are deposited separately (see repository README.md).
# Set environment variables below to point to your local copies.
# ==============================================================================
set -euo pipefail

FASTQ_DIR="${FASTQ_DIR:-./00_fastq}"
TRIM_OUT="${TRIM_OUT:-./01_trimmed}"
KALLISTO_OUT="${KALLISTO_OUT:-./02_kallisto}"
TRIMMOMATIC_JAR="${TRIMMOMATIC_JAR:-./Trimmomatic-0.39/trimmomatic-0.39.jar}"
ADAPTERS="${ADAPTERS:-TruSeq3-PE.fa}"
KALLISTO_IDX="${KALLISTO_IDX:-./mouse_index.idx}"
THREADS="${THREADS:-4}"

SAMPLES=(
  1574 1575 1576 1577 1657 1659 1660
  1705 1706 1708 1741 1744 1746 1747
  1748 1749 1750 1751 1754 1755
)

mkdir -p "$TRIM_OUT" "$KALLISTO_OUT"

for s in "${SAMPLES[@]}"; do
  echo "== Trimming sample ${s} =="
  java -jar "$TRIMMOMATIC_JAR" PE -threads "$THREADS" \
    "${FASTQ_DIR}/${s}_R1_001.fastq.gz" "${FASTQ_DIR}/${s}_R2_001.fastq.gz" \
    "${TRIM_OUT}/${s}_R1_paired.fastq.gz" "${TRIM_OUT}/${s}_R1_unpaired.fastq.gz" \
    "${TRIM_OUT}/${s}_R2_paired.fastq.gz" "${TRIM_OUT}/${s}_R2_unpaired.fastq.gz" \
    "ILLUMINACLIP:${ADAPTERS}:2:30:10:2:True" LEADING:3 TRAILING:3 MINLEN:36

  echo "== Quantifying sample ${s} with Kallisto =="
  kallisto quant -i "$KALLISTO_IDX" -t "$THREADS" -b 100 \
    -o "${KALLISTO_OUT}/${s}_output" \
    "${TRIM_OUT}/${s}_R1_paired.fastq.gz" "${TRIM_OUT}/${s}_R2_paired.fastq.gz"
done

echo "Done. Set KALLISTO_DIR=${KALLISTO_OUT} when running scripts/01_deseq2_and_plots.R."
