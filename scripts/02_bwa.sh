#!/bin/bash
# =============================================================================
# scripts/02_bwa.sh - Align trimmed reads to reference genome
# =============================================================================
# Usage: bash scripts/02_bwa.sh
#
# Input : results/01_trimmed/*_{1,2}_trimmed.fastq.gz
# Output: results/02_bam/*.sorted.bam
#         results/02_bam/*.flagstat.txt
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/../config/params.sh"

IN_DIR="./results/01_trimmed"
OUT_DIR="./results/02_bam"
mkdir -p "$OUT_DIR"

echo "=== Step 2: BWA alignment ==="
echo "Input : ${IN_DIR}/*_trimmed.fastq.gz"
echo "Ref   : ${REF_GENOME}"
echo "Output: ${OUT_DIR}/"

# Check reference exists
if [ ! -f "$REF_GENOME" ]; then
    echo "ERROR: Reference genome not found: ${REF_GENOME}"
    echo "Place your BWA-indexed hg38.fa in data/reference/ or set REF_GENOME"
    exit 1
fi

# Process all trimmed FASTQ pairs
for R1 in ${IN_DIR}/*_1_trimmed.fastq.gz; do
    [ -e "$R1" ] || { echo "No trimmed files in ${IN_DIR}/"; exit 1; }
    
    BASENAME=$(basename "$R1" _1_trimmed.fastq.gz)
    R2="${IN_DIR}/${BASENAME}_2_trimmed.fastq.gz"
    BAM="${OUT_DIR}/${BASENAME}.sorted.bam"
    
    if [ ! -f "$R2" ]; then
        echo "WARNING: Missing R2 for ${BASENAME}, skipping"
        continue
    fi
    
    echo "[$(date +%H:%M:%S)] Aligning ${BASENAME} ..."
    
    bwa mem -t "$THREADS" -M "$REF_GENOME" "$R1" "$R2" 2> "${OUT_DIR}/${BASENAME}.bwa.log" | \
        samtools sort -@ 2 -o "$BAM" -
    
    samtools index "$BAM"
    samtools flagstat "$BAM" > "${OUT_DIR}/${BASENAME}.flagstat.txt"
    
    echo "[$(date +%H:%M:%S)] ${BASENAME} done. Mapped reads: $(samtools view -c -F 4 "$BAM")"
done

echo "=== Step 2 complete. BAM files in ${OUT_DIR}/ ==="
