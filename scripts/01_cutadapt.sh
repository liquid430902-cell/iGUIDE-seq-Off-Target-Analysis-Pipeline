#!/bin/bash
# =============================================================================
# scripts/01_cutadapt.sh - Trim iGUIDE/GUIDE adapters from raw FASTQ
# =============================================================================
# Usage: bash scripts/01_cutadapt.sh [adapter_type]
#   adapter_type: "iguide" (default) or "guide"
#
# Input : data/raw/*_{1,2}.fastq.gz  (paired-end FASTQ files)
# Output: results/01_trimmed/*_{1,2}_trimmed.fastq.gz
#         results/01_trimmed/*_cutadapt.log
# =============================================================================

set -euo pipefail

# Load configuration
source "$(dirname "$0")/../config/params.sh"

ADAPTER_TYPE="${1:-iguide}"
RAW_DIR="./data/raw"
OUT_DIR="./results/01_trimmed"
mkdir -p "$OUT_DIR"

# Select adapter sequence
if [ "$ADAPTER_TYPE" == "iguide" ]; then
    ADAPTER="$IGUIDE_ADAPTER"
    echo "Using iGUIDE adapter: ${ADAPTER}"
else
    ADAPTER="$GUIDE_ADAPTER"
    echo "Using GUIDE-seq adapter: ${ADAPTER}"
fi

echo "=== Step 1: Adapter trimming ==="
echo "Input : ${RAW_DIR}/*_{1,2}.fastq.gz"
echo "Output: ${OUT_DIR}/"

# Process all paired-end FASTQ files in data/raw/
for R1 in ${RAW_DIR}/*_1.fastq.gz; do
    [ -e "$R1" ] || { echo "No FASTQ files found in ${RAW_DIR}/"; exit 1; }
    
    BASENAME=$(basename "$R1" _1.fastq.gz)
    R2="${RAW_DIR}/${BASENAME}_2.fastq.gz"
    
    if [ ! -f "$R2" ]; then
        echo "WARNING: Missing R2 for ${BASENAME}, skipping"
        continue
    fi
    
    echo "[$(date +%H:%M:%S)] Processing ${BASENAME} ..."
    
    cutadapt \
        -G "$ADAPTER" \
        -o "${OUT_DIR}/${BASENAME}_1_trimmed.fastq.gz" \
        -p "${OUT_DIR}/${BASENAME}_2_trimmed.fastq.gz" \
        --minimum-length 20 \
        --discard-untrimmed \
        "$R1" "$R2" \
        > "${OUT_DIR}/${BASENAME}_cutadapt.log" 2>&1
    
    echo "[$(date +%H:%M:%S)] ${BASENAME} done."
done

echo "=== Step 1 complete. Trimmed files in ${OUT_DIR}/ ==="
