#!/usr/bin/env bash
set -euo pipefail
# ==============================================================================
# ChIP-Seq / CUT&RUN Upstream Processing Pipeline
# Author: CompBio-ResearchAnalyst
#
# Description:
#   Quality control, adapter trimming, alignment, deduplication, and peak
#   calling pipeline for ChIP-seq or CUT&RUN data. Produces BAM files,
#   bigWig tracks, and MACS2 peaks ready for downstream differential
#   binding and motif analysis.
#
# Steps:
#   1. FastQC - raw read quality assessment
#   2. Trim Galore - adapter trimming + quality filtering
#   3. Bowtie2 - reference genome alignment
#   4. SAMtools - sorting, indexing, flagstat QC
#   5. Picard MarkDuplicates - PCR duplicate removal
#   6. bamCoverage (deepTools) - BigWig track generation (RPKM normalized)
#   7. MACS2 - peak calling (with input/IgG control)
#   8. FRiP score calculation - fraction of reads in peaks
# ==============================================================================

# ------------------------------------------------------------------------------
# CONFIGURATION - edit before running
# ------------------------------------------------------------------------------

THREADS=8
GENOME_INDEX="YOUR_BOWTIE2_INDEX"       # e.g. path/to/hg38/hg38
GENOME_SIZE="hs"                         # MACS2 genome size: "hs" or "mm"
EFFECTIVE_GENOME_SIZE=2700000000         # for deepTools bamCoverage (hg38)
BLACKLIST_BED="YOUR_BLACKLIST_BED"       # ENCODE blacklist - e.g. hg38-blacklist.v2.bed

# Sample configuration
# Format: SAMPLE_NAME:FASTQ_R1:FASTQ_R2:INPUT_BAM
# For single-end, leave FASTQ_R2 empty: SAMPLE_NAME:FASTQ_R1::INPUT_BAM
# INPUT_BAM: path to matched input/IgG control BAM (already processed)
# Set INPUT_BAM to "none" if no control available (not recommended)
SAMPLES=(
  "SAMPLE_CHIP_1:sample1_R1.fastq.gz:sample1_R2.fastq.gz:input_control.bam"
  "SAMPLE_CHIP_2:sample2_R1.fastq.gz:sample2_R2.fastq.gz:input_control.bam"
)

# Output directories
OUT_DIR="chipseq_outputs"
FASTQC_DIR="${OUT_DIR}/fastqc"
TRIM_DIR="${OUT_DIR}/trimmed"
ALIGN_DIR="${OUT_DIR}/aligned"
BAM_DIR="${OUT_DIR}/bam_final"
BIGWIG_DIR="${OUT_DIR}/bigwigs"
PEAK_DIR="${OUT_DIR}/peaks"
QC_DIR="${OUT_DIR}/qc_summary"

# MACS2 parameters
MACS2_QVAL=0.05              # q-value cutoff for peak calling
MACS2_FORMAT="BAMPE"         # BAMPE for paired-end; BAM for single-end

# ------------------------------------------------------------------------------
# SETUP
# ------------------------------------------------------------------------------
mkdir -p "${FASTQC_DIR}" "${TRIM_DIR}" "${ALIGN_DIR}" \
         "${BAM_DIR}" "${BIGWIG_DIR}" "${PEAK_DIR}" "${QC_DIR}"

echo "[INFO] Output directories created under ${OUT_DIR}/"
echo "[INFO] Samples to process: ${#SAMPLES[@]}"

# FRiP summary file
FRIP_SUMMARY="${QC_DIR}/frip_scores.txt"
echo -e "Sample\tTotal_Reads\tReads_in_Peaks\tFRiP" > "${FRIP_SUMMARY}"

# ------------------------------------------------------------------------------
# STEP 1: FastQC - Raw Read Quality Assessment
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 1] Running FastQC on raw reads..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  FastQC: ${SAMPLE}"
  if [ -n "${R2}" ]; then
    fastqc "${R1}" "${R2}" -o "${FASTQC_DIR}" -t "${THREADS}" --quiet
  else
    fastqc "${R1}" -o "${FASTQC_DIR}" -t "${THREADS}" --quiet
  fi
done

echo "[STEP 1] FastQC complete. Check ${FASTQC_DIR}/ for reports."

# ------------------------------------------------------------------------------
# STEP 2: Trim Galore - Adapter Trimming + Quality Filtering
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 2] Trimming adapters with Trim Galore..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  Trimming: ${SAMPLE}"

  if [ -n "${R2}" ]; then
    # Paired-end
    trim_galore \
      --paired \
      --quality 20 \
      --length 25 \
      --cores "${THREADS}" \
      --output_dir "${TRIM_DIR}" \
      "${R1}" "${R2}"
  else
    # Single-end
    trim_galore \
      --quality 20 \
      --length 25 \
      --cores "${THREADS}" \
      --output_dir "${TRIM_DIR}" \
      "${R1}"
  fi
done

echo "[STEP 2] Trimming complete."

# ------------------------------------------------------------------------------
# STEP 3: Bowtie2 Alignment
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 3] Aligning with Bowtie2..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  Aligning: ${SAMPLE}"

  SAM_OUT="${ALIGN_DIR}/${SAMPLE}.sam"

  if [ -n "${R2}" ]; then
    # Paired-end: Trim Galore's --paired mode names outputs *_val_1.fq.gz /
    # *_val_2.fq.gz (NOT *_trimmed.fq.gz - that suffix is single-end only).
    TRIM_R1="${TRIM_DIR}/$(basename ${R1%.fastq.gz})_val_1.fq.gz"
    TRIM_R2="${TRIM_DIR}/$(basename ${R2%.fastq.gz})_val_2.fq.gz"
    bowtie2 \
      -x "${GENOME_INDEX}" \
      -1 "${TRIM_R1}" \
      -2 "${TRIM_R2}" \
      -p "${THREADS}" \
      --no-mixed \
      --no-discordant \
      --no-unal \
      -X 1000 \
      -S "${SAM_OUT}" \
      2> "${QC_DIR}/${SAMPLE}_bowtie2.log"
  else
    # Single-end: Trim Galore names output *_trimmed.fq.gz
    TRIM_R1="${TRIM_DIR}/$(basename ${R1%.fastq.gz})_trimmed.fq.gz"
    bowtie2 \
      -x "${GENOME_INDEX}" \
      -U "${TRIM_R1}" \
      -p "${THREADS}" \
      --no-unal \
      -S "${SAM_OUT}" \
      2> "${QC_DIR}/${SAMPLE}_bowtie2.log"
  fi

  echo "  Alignment rate for ${SAMPLE}:"
  grep "overall alignment rate" "${QC_DIR}/${SAMPLE}_bowtie2.log"
done

echo "[STEP 3] Alignment complete."

# ------------------------------------------------------------------------------
# STEP 4: SAMtools - Sort, Index, Remove Blacklist, Flagstat
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 4] SAMtools: sorting, blacklist filtering, indexing..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  Processing: ${SAMPLE}"

  SAM_IN="${ALIGN_DIR}/${SAMPLE}.sam"
  BAM_SORTED="${ALIGN_DIR}/${SAMPLE}_sorted.bam"
  BAM_FILTERED="${ALIGN_DIR}/${SAMPLE}_filtered.bam"

  # Convert, sort, filter MAPQ >= 30
  samtools view -@ "${THREADS}" -bS -q 30 "${SAM_IN}" | \
    samtools sort -@ "${THREADS}" -o "${BAM_SORTED}"
  samtools index "${BAM_SORTED}"

  # Remove blacklist regions
  bedtools intersect \
    -v \
    -abam "${BAM_SORTED}" \
    -b "${BLACKLIST_BED}" \
    > "${BAM_FILTERED}"
  samtools index "${BAM_FILTERED}"

  # Flagstat QC
  samtools flagstat "${BAM_FILTERED}" \
    > "${QC_DIR}/${SAMPLE}_flagstat.txt"

  # Clean up SAM
  rm -f "${SAM_IN}" "${BAM_SORTED}" "${BAM_SORTED}.bai"

  echo "  Flagstat saved: ${QC_DIR}/${SAMPLE}_flagstat.txt"
done

echo "[STEP 4] Filtering complete."

# ------------------------------------------------------------------------------
# STEP 5: Picard MarkDuplicates - PCR Duplicate Removal
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 5] Removing PCR duplicates with Picard..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  Deduplicating: ${SAMPLE}"

  BAM_IN="${ALIGN_DIR}/${SAMPLE}_filtered.bam"
  BAM_DEDUP="${BAM_DIR}/${SAMPLE}_dedup.bam"
  METRICS="${QC_DIR}/${SAMPLE}_dup_metrics.txt"

  picard MarkDuplicates \
    INPUT="${BAM_IN}" \
    OUTPUT="${BAM_DEDUP}" \
    METRICS_FILE="${METRICS}" \
    REMOVE_DUPLICATES=true \
    VALIDATION_STRINGENCY=LENIENT \
    QUIET=true

  samtools index "${BAM_DEDUP}"
  echo "  Dedup BAM: ${BAM_DEDUP}"
done

echo "[STEP 5] Deduplication complete."

# ------------------------------------------------------------------------------
# STEP 6: bamCoverage - BigWig Track Generation (RPKM normalized)
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 6] Generating bigWig tracks with deepTools bamCoverage..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  BigWig: ${SAMPLE}"

  BAM_DEDUP="${BAM_DIR}/${SAMPLE}_dedup.bam"
  BW_OUT="${BIGWIG_DIR}/${SAMPLE}_RPKM.bw"

  bamCoverage \
    --bam "${BAM_DEDUP}" \
    --outFileName "${BW_OUT}" \
    --outFileFormat bigwig \
    --normalizeUsing RPKM \
    --effectiveGenomeSize "${EFFECTIVE_GENOME_SIZE}" \
    --ignoreForNormalization chrX \
    --extendReads \
    --numberOfProcessors "${THREADS}" \
    --blackListFileName "${BLACKLIST_BED}" \
    --skipNonCoveredRegions \
    --verbose 2>/dev/null

  echo "  BigWig saved: ${BW_OUT}"
done

echo "[STEP 6] BigWig generation complete."

# ------------------------------------------------------------------------------
# STEP 7: MACS2 - Peak Calling with Input Control
# ------------------------------------------------------------------------------
echo ""
echo "[STEP 7] Calling peaks with MACS2..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"
  echo "  Peak calling: ${SAMPLE}"

  BAM_DEDUP="${BAM_DIR}/${SAMPLE}_dedup.bam"

  if [ "${INPUT}" != "none" ] && [ -f "${INPUT}" ]; then
    # With input/IgG control - recommended
    macs2 callpeak \
      -t "${BAM_DEDUP}" \
      -c "${INPUT}" \
      -f "${MACS2_FORMAT}" \
      -g "${GENOME_SIZE}" \
      -n "${SAMPLE}" \
      --outdir "${PEAK_DIR}" \
      -q "${MACS2_QVAL}" \
      --keep-dup all \
      2> "${QC_DIR}/${SAMPLE}_macs2.log"
  else
    # Without control - use with caution
    echo "  WARNING: No input control for ${SAMPLE} - peak FDR may be inflated."
    macs2 callpeak \
      -t "${BAM_DEDUP}" \
      -f "${MACS2_FORMAT}" \
      -g "${GENOME_SIZE}" \
      -n "${SAMPLE}" \
      --outdir "${PEAK_DIR}" \
      -q "${MACS2_QVAL}" \
      --keep-dup all \
      --nolambda \
      2> "${QC_DIR}/${SAMPLE}_macs2.log"
  fi

  PEAK_COUNT=$(wc -l < "${PEAK_DIR}/${SAMPLE}_peaks.narrowPeak" 2>/dev/null || echo "0")
  echo "  Peaks called: ${PEAK_COUNT}"
done

echo "[STEP 7] Peak calling complete."

# ------------------------------------------------------------------------------
# STEP 8: FRiP Score - Fraction of Reads in Peaks
# ------------------------------------------------------------------------------
# FRiP >= 0.01 is ENCODE minimum; >= 0.05 is acceptable; >= 0.20 is good
# for TF ChIP-seq. CUT&RUN typically achieves higher FRiP (> 0.30).
echo ""
echo "[STEP 8] Calculating FRiP scores..."

for ENTRY in "${SAMPLES[@]}"; do
  IFS=':' read -r SAMPLE R1 R2 INPUT <<< "${ENTRY}"

  BAM_DEDUP="${BAM_DIR}/${SAMPLE}_dedup.bam"
  PEAKS="${PEAK_DIR}/${SAMPLE}_peaks.narrowPeak"

  if [ -f "${PEAKS}" ]; then
    TOTAL=$(samtools view -c "${BAM_DEDUP}")
    IN_PEAKS=$(bedtools intersect \
      -a "${BAM_DEDUP}" \
      -b "${PEAKS}" \
      -u | samtools view -c)
    FRIP=$(awk "BEGIN {printf \"%.4f\", ${IN_PEAKS}/${TOTAL}}")
    echo -e "${SAMPLE}\t${TOTAL}\t${IN_PEAKS}\t${FRIP}" >> "${FRIP_SUMMARY}"
    echo "  ${SAMPLE}: FRiP = ${FRIP}"
  fi
done

echo ""
echo "=== PIPELINE COMPLETE ==="
echo "FRiP summary: ${FRIP_SUMMARY}"
echo "Peaks:        ${PEAK_DIR}/"
echo "BigWigs:      ${BIGWIG_DIR}/"
echo "Final BAMs:   ${BAM_DIR}/"
echo ""
echo "Proceed to: Rscript 02_differential_binding.R"
