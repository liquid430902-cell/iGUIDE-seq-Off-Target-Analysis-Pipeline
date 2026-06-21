#!/bin/bash
# =============================================================================
# scripts/05_bulge_analysis.sh - Bulge-aware Smith-Waterman alignment
# =============================================================================
# Usage: bash scripts/05_bulge_analysis.sh
#
# Input : results/03_peaks/*_peaks_filtered.bed
# Output: results/05_bulge/*_bulge.tsv
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/../config/params.sh"

IN_DIR="./results/03_peaks"
OUT_DIR="./results/05_bulge"
mkdir -p "$OUT_DIR"

echo "=== Step 5: Bulge-aware analysis ==="
echo "Input : ${IN_DIR}/*_peaks_filtered.bed"
echo "Output: ${OUT_DIR}/"

REF_FA="${REF_GENOME}"
if [ ! -f "$REF_FA" ]; then
    echo "ERROR: Reference genome FASTA not found: ${REF_FA}"
    exit 1
fi

# Process all peak files
for bed in ${IN_DIR}/*_peaks_filtered.bed; do
    [ -e "$bed" ] || { echo "No peak files in ${IN_DIR}/"; exit 1; }
    
    SAMPLE=$(basename "$bed" _peaks_filtered.bed)
    echo "[$(date +%H:%M:%S)] Processing ${SAMPLE} ..."
    
    # Create slop BED
    TMP_BED=$(mktemp)
    awk -v OFS="\t" -v slop="$SLOP" '{
        start = $2 - slop; end = $3 + slop;
        if (start < 0) start = 0;
        print $1, start, end, $4
    }' "$bed" > "$TMP_BED"
    
    # Extract FASTA
    TMP_FA=$(mktemp)
    bedtools getfasta -fi "$REF_FA" -bed "$TMP_BED" -fo "$TMP_FA" 2>/dev/null
    
    # Run bulge-aware alignment
    python3 "$(dirname "$0")/../src/bulge_sw_strict.py" "$TMP_FA" "$TMP_BED" \
        > "${OUT_DIR}/${SAMPLE}_bulge.tsv"
    
    rm -f "$TMP_BED" "$TMP_FA"
    
    CNT=$(grep -c -v '^Chr' "${OUT_DIR}/${SAMPLE}_bulge.tsv" || true)
    echo "  ${SAMPLE}: ${CNT} bulge-containing sites"
done

echo ""
echo "--- Cross-sample summary ---"
python3 "$(dirname "$0")/../src/summarize_bulge.py" "$OUT_DIR"

echo "=== Step 5 complete. Results in ${OUT_DIR}/ ==="
