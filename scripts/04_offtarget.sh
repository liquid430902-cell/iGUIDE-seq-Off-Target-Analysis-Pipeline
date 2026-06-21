#!/bin/bash
# =============================================================================
# scripts/04_offtarget.sh - Off-target site identification (Step 4)
# =============================================================================
# Usage: bash scripts/04_offtarget.sh
#
# Input : results/03_peaks/*_peaks_filtered.bed
# Output: results/04_offtarget/*_candidates.bed
#         results/04_offtarget/consensus_*.bed (per-donor)
# =============================================================================

set -euo pipefail

source "$(dirname "$0")/../config/params.sh"

IN_DIR="./results/03_peaks"
OUT_DIR="./results/04_offtarget"
mkdir -p "$OUT_DIR"

echo "=== Step 4: Off-target identification ==="
echo "Input : ${IN_DIR}/*_peaks_filtered.bed"
echo "Output: ${OUT_DIR}/"

# Check reference FASTA (non-indexed, for bedtools getfasta)
REF_FA="${REF_GENOME}"
if [ ! -f "$REF_FA" ]; then
    echo "ERROR: Reference genome FASTA not found: ${REF_FA}"
    exit 1
fi

# ------------------------------------------------------------------
# Part 1: Per-sample alignment (sliding-window ungapped alignment)
# ------------------------------------------------------------------
echo "--- Part 1: Per-sample off-target alignment ---"

for bed in ${IN_DIR}/*_peaks_filtered.bed; do
    [ -e "$bed" ] || { echo "No peak files in ${IN_DIR}/"; exit 1; }
    
    SAMPLE=$(basename "$bed" _peaks_filtered.bed)
    echo "[$(date +%H:%M:%S)] Processing ${SAMPLE} ..."
    
    # Create slop BED (extend peaks by SLOP bp)
    TMP_BED=$(mktemp)
    awk -v OFS="\t" -v slop="$SLOP" '{
        start = $2 - slop; end = $3 + slop;
        if (start < 0) start = 0;
        print $1, start, end, $4, $2, $3
    }' "$bed" > "$TMP_BED"
    
    # Extract FASTA and pipe to Python aligner
    bedtools getfasta -fi "$REF_FA" -bed "$TMP_BED" -fo /dev/stdout 2>/dev/null | \
        python3 "$(dirname "$0")/../src/offtarget_align.py" \
            "$TMP_BED" "$SGRNA" "$CUTOFF_MISMATCH" \
        > "${OUT_DIR}/${SAMPLE}_candidates.bed"
    
    rm -f "$TMP_BED"
    
    CNT=$(grep -c -v '^#' "${OUT_DIR}/${SAMPLE}_candidates.bed" || true)
    echo "  ${SAMPLE}: ${CNT} candidate off-target sites"
done

# ------------------------------------------------------------------
# Part 2: Donor clustering (requires donor_groups.tsv)
# ------------------------------------------------------------------
echo "--- Part 2: Donor clustering ---"

DONOR_FILE="./data/donor_groups.tsv"
if [ ! -f "$DONOR_FILE" ]; then
    echo "WARNING: ${DONOR_FILE} not found. Skipping donor clustering."
    echo "Create donor_groups.tsv to define sample-to-donor mappings:"
    echo -e "donor_id\tsample1\tsample2\t..."
    echo "Step 4 Part 1 complete. Candidates in ${OUT_DIR}/"
    exit 0
fi

python3 << 'PYEOF'
import os, sys
from collections import defaultdict

out_dir = "./results/04_offtarget"
donor_file = "./data/donor_groups.tsv"
slop = int(os.environ.get("SLOP", "25"))
min_reps = int(os.environ.get("MIN_REPLICATES", "3"))
cluster_dist = int(os.environ.get("DONOR_CLUSTER_DIST", "30"))

# Read donor grouping
with open(donor_file) as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        donor_key = parts[0]
        samples = parts[1:]
        
        print(f"Clustering {donor_key} ({len(samples)} replicates) ...")
        
        all_sites = []
        for s in samples:
            fpath = f"{out_dir}/{s}_candidates.bed"
            if not os.path.exists(fpath):
                continue
            with open(fpath) as fin:
                for ln in fin:
                    if ln.startswith("#"):
                        continue
                    cols = ln.strip().split("\t")
                    if len(cols) < 8:
                        continue
                    chrom = cols[0]
                    match_start = int(cols[4])
                    match_end = int(cols[5])
                    reads = int(cols[3])
                    mm = int(cols[6])
                    all_sites.append((chrom, match_start, match_end, reads, mm, s))
        
        if not all_sites:
            print(f"  No candidates for {donor_key}")
            continue
        
        # Cluster by chromosome
        by_chrom = defaultdict(list)
        for chrom, ms, me, reads, mm, s in all_sites:
            by_chrom[chrom].append((ms, me, reads, mm, s))
        
        clusters = []
        for chrom, sites in by_chrom.items():
            sites.sort(key=lambda x: x[0])
            i = 0
            while i < len(sites):
                cluster = [sites[i]]
                j = i + 1
                while j < len(sites) and (sites[j][0] - sites[j-1][0]) <= cluster_dist:
                    cluster.append(sites[j])
                    j += 1
                
                unique_samples = sorted(set(item[4] for item in cluster))
                n_replicates = len(unique_samples)
                avg_start = int(round(sum(x[0] for x in cluster) / len(cluster)))
                avg_end = avg_start + 20
                total_reads = sum(x[2] for x in cluster)
                avg_mm = sum(x[3] for x in cluster) / len(cluster)
                clusters.append((chrom, avg_start, avg_end, n_replicates, total_reads, round(avg_mm, 1)))
                i = j
        
        clusters.sort(key=lambda x: x[4], reverse=True)
        
        out_file = f"{out_dir}/consensus_{donor_key}.bed"
        with open(out_file, "w") as fout:
            fout.write("#chrom\tstart\tend\treplicates\ttotal_reads\tavg_mismatches\n")
            for c in clusters:
                if c[3] >= min_reps:
                    fout.write(f"{c[0]}\t{c[1]}\t{c[2]}\t{c[3]}\t{c[4]}\t{c[5]}\n")
        
        hc = sum(1 for c in clusters if c[3] >= min_reps)
        print(f"  {donor_key}: {len(clusters)} clusters, {hc} high-confidence (>={min_reps} replicates)")

PYEOF

echo "=== Step 4 complete. Results in ${OUT_DIR}/ ==="
