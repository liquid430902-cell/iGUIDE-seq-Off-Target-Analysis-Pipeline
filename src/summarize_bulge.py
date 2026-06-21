#!/usr/bin/env python3
# =============================================================================
# src/summarize_bulge.py - Cross-sample bulge site summary
# =============================================================================
# Usage: python3 src/summarize_bulge.py <bulge_output_dir>
#
# Input : results/05_bulge/*_bulge.tsv (from bulge_sw_strict.py)
# Output: Printed statistics + cross-sample consistent sites
# =============================================================================

import os
import sys
import glob
import csv
from collections import defaultdict, Counter


def main():
    if len(sys.argv) < 2:
        out_dir = "./results/05_bulge"
    else:
        out_dir = sys.argv[1]

    all_bulge = []
    stats = []

    # Process all bulge TSV files in the directory
    tsv_files = sorted(glob.glob(f"{out_dir}/*_bulge.tsv"))
    if not tsv_files:
        print(f"No *_bulge.tsv files found in {out_dir}/")
        sys.exit(1)

    for tsv in tsv_files:
        sample = os.path.basename(tsv).replace("_bulge.tsv", "")
        with open(tsv) as f:
            rows = list(csv.DictReader(f, delimiter="\t"))

        total = len(rows)
        bulge_rows = [r for r in rows if int(r.get("Bulges", "0")) >= 1]
        bulge_n = len(bulge_rows)

        avg_edits = (sum(int(r["TotalEdits"]) for r in bulge_rows) / bulge_n
                     if bulge_n > 0 else 0)
        avg_mm = (sum(int(r["MM"]) for r in bulge_rows) / bulge_n
                  if bulge_n > 0 else 0)

        stats.append({
            "Sample": sample,
            "Total": total,
            "Bulge": bulge_n,
            "Ratio": f"{bulge_n / total * 100:.1f}%" if total > 0 else "0%",
            "AvgEdits": round(avg_edits, 2),
            "AvgMM": round(avg_mm, 2),
        })

        for r in bulge_rows:
            r["Sample"] = sample
            all_bulge.append(r)

    # Print per-sample stats
    print("=" * 80)
    print("Per-Sample Bulge Statistics")
    print("=" * 80)
    print(f"{'Sample':<20} {'Total':<8} {'Bulge':<8} {'Ratio':<8} "
          f"{'AvgEdits':<10} {'AvgMM':<8}")
    print("-" * 80)
    for s in stats:
        print(f"{s['Sample']:<20} {s['Total']:<8} {s['Bulge']:<8} "
              f"{s['Ratio']:<8} {s['AvgEdits']:<10} {s['AvgMM']:<8}")

    # Cross-sample consistency
    print("\n" + "=" * 80)
    print("Cross-Sample Consistent Bulge Sites (>= 2 samples)")
    print("=" * 80)

    coord_counts = Counter()
    coord_samples = defaultdict(list)
    coord_details = {}

    for r in all_bulge:
        coord = f"{r['Chr']}:{r['Start']}-{r['End']}"
        coord_counts[coord] += 1
        coord_samples[coord].append(r["Sample"])
        if coord not in coord_details:
            coord_details[coord] = r

    consistent = [(c, n, coord_samples[c], coord_details[c])
                  for c, n in coord_counts.items() if n >= 2]
    consistent.sort(key=lambda x: x[1], reverse=True)

    print(f"{'Coordinate':<30} {'N':<5} {'Samples'}")
    print("-" * 80)
    for coord, n, samples, _ in consistent:
        print(f"{coord:<30} {n:<5} {', '.join(samples)}")

    # Summary
    total_peaks = sum(s["Total"] for s in stats)
    total_bulge = sum(s["Bulge"] for s in stats)
    print(f"\n{'='*80}")
    print("Summary")
    print(f"  Total strict-filtered peaks: {total_peaks}")
    print(f"  Total bulge sites:          {total_bulge}")
    print(f"  Bulge fraction:             {total_bulge/total_peaks*100:.1f}%")
    print(f"  Cross-sample consistent:    {len(consistent)} (>= 2 samples)")
    print(f"{'='*80}")


if __name__ == "__main__":
    main()
