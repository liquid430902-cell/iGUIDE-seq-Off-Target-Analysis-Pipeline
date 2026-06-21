#!/bin/bash
# =============================================================================
# scripts/03_peak_calling.sh - Identify dsODN integration peaks
# =============================================================================
# Usage: bash scripts/03_peak_calling.sh
#
# Input : results/02_bam/*.sorted.bam
# Output: results/03_peaks/*_peaks_filtered.bed
#         (BED4: chrom start end reads)
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/../config/params.sh"

IN_DIR="./results/02_bam"
OUT_DIR="./results/03_peaks"
mkdir -p "$OUT_DIR"

echo "=== Step 3: Peak calling ==="
echo "Input : ${IN_DIR}/*.sorted.bam"
echo "Output: ${OUT_DIR}/"

for bam in ${IN_DIR}/*.sorted.bam; do
    [ -e "$bam" ] || { echo "No BAM files in ${IN_DIR}/"; exit 1; }
    
    SAMPLE=$(basename "$bam" .sorted.bam)
    echo "Processing ${SAMPLE} ..."
    
    # 1. Filter: MAPQ>=20, properly paired R2, exclude secondary/supplementary
    samtools view -b -q 20 -f 130 -F 2304 "$bam" > "${OUT_DIR}/${SAMPLE}_tmp.bam"
    
    # 2. BAM to BED, extract 5' end coordinates
    bedtools bamtobed -i "${OUT_DIR}/${SAMPLE}_tmp.bam" | \
        awk '$6=="+"{print $1"\t"$2"\t"$2+1} $6=="-"{print $1"\t"$3-1"\t"$3}' | \
        sort -k1,1 -k2,2n > "${OUT_DIR}/${SAMPLE}_R2_5prime.bed"
    
    # 3. Merge nearby breakpoints (10bp window) and count
    bedtools merge -d 10 -c 1 -o count \
        -i "${OUT_DIR}/${SAMPLE}_R2_5prime.bed" \
        > "${OUT_DIR}/${SAMPLE}_peaks_merged.bed"
    
    # 4. Filter: keep peaks with >= CUTOFF_READS
    awk -v minreads="$CUTOFF_READS" '$4 >= minreads' \
        "${OUT_DIR}/${SAMPLE}_peaks_merged.bed" \
        > "${OUT_DIR}/${SAMPLE}_peaks_filtered.bed"
    
    # Cleanup temp files
    rm -f "${OUT_DIR}/${SAMPLE}_tmp.bam" "${OUT_DIR}/${SAMPLE}_R2_5prime.bed"
    
    PEAKS=$(wc -l < "${OUT_DIR}/${SAMPLE}_peaks_filtered.bed")
    echo "  ${SAMPLE}: ${PEAKS} peaks (reads >= ${CUTOFF_READS})"
done

echo "=== Step 3 complete. Filtered peaks in ${OUT_DIR}/ ==="
