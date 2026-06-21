#!/usr/bin/env python3
# =============================================================================
# src/offtarget_align.py - Sliding-window ungapped off-target alignment
# =============================================================================
# Usage: python3 src/offtarget_align.py <slop.bed> <sgRNA> <mismatch_threshold>
#
# Input : BED file (peak coords) + FASTA sequences via stdin
# Output: #chr ext_start ext_end reads match_start match_end mm strand
# =============================================================================

import sys


def count_mismatch(a: str, b: str) -> int:
    """Count mismatches between two equal-length strings."""
    return sum(1 for x, y in zip(a, b) if x != y)


def align_sequence(seq: str, ext_start: int, ext_end: int, reads: int,
                   orig_start: int, orig_end: int,
                   sgRNA: str, sgRNA_RC: str, threshold: int):
    """Find best ungapped alignment of sgRNA to extracted sequence."""
    sg_len = len(sgRNA)
    orig_mid = (orig_start + orig_end) / 2.0

    best_mm = sg_len + 1
    best_strand = "NA"
    best_start = None
    best_distance = float("inf")

    seq = seq.upper()

    # Forward strand
    for i in range(len(seq) - sg_len + 1):
        sub = seq[i:i + sg_len]
        mm = count_mismatch(sub, sgRNA)
        candidate_start = ext_start + i
        dist = abs(candidate_start - orig_mid)
        if mm < best_mm or (mm == best_mm and dist < best_distance):
            best_mm = mm
            best_strand = "+"
            best_start = candidate_start
            best_distance = dist

    # Reverse strand (reverse complement)
    rev_seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    for i in range(len(rev_seq) - sg_len + 1):
        sub = rev_seq[i:i + sg_len]
        mm = count_mismatch(sub, sgRNA)
        orig_offset = len(seq) - sg_len - i
        candidate_start = ext_start + orig_offset
        dist = abs(candidate_start - orig_mid)
        if mm < best_mm or (mm == best_mm and dist < best_distance):
            best_mm = mm
            best_strand = "-"
            best_start = candidate_start
            best_distance = dist

    if best_mm <= threshold and best_start is not None:
        match_end = best_start + sg_len
        return (ext_start, ext_end, reads, best_start, match_end, best_mm, best_strand)
    return None


def main():
    if len(sys.argv) < 4:
        print("Usage: python3 src/offtarget_align.py <slop.bed> <sgRNA> <threshold>",
              file=sys.stderr)
        sys.exit(1)

    bed_file = sys.argv[1]
    sgRNA = sys.argv[2].upper()
    sgRNA_RC = sgRNA.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    threshold = int(sys.argv[3])

    # Read BED records
    records = []
    with open(bed_file) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            chrom = parts[0]
            ext_start = int(parts[1])
            ext_end = int(parts[2])
            reads = int(parts[3])
            orig_start = int(parts[4])
            orig_end = int(parts[5])
            records.append((chrom, ext_start, ext_end, reads, orig_start, orig_end))

    # Header
    print("#chr\text_start\text_end\treads\tmatch_start\tmatch_end\t"
          "mismatches\tstrand")

    # Read FASTA from stdin and align
    seq_idx = 0
    seq_lines = []

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if seq_lines and seq_idx < len(records):
                seq = "".join(seq_lines)
                chrom, ext_start, ext_end, reads, orig_start, orig_end = records[seq_idx]
                result = align_sequence(seq, ext_start, ext_end, reads,
                                        orig_start, orig_end,
                                        sgRNA, sgRNA_RC, threshold)
                if result:
                    es, ee, rd, ms, me, mm, st = result
                    print(f"{chrom}\t{es}\t{ee}\t{rd}\t{ms}\t{me}\t{mm}\t{st}")
                seq_idx += 1
            seq_lines = []
        else:
            seq_lines.append(line)

    # Last sequence
    if seq_lines and seq_idx < len(records):
        seq = "".join(seq_lines)
        chrom, ext_start, ext_end, reads, orig_start, orig_end = records[seq_idx]
        result = align_sequence(seq, ext_start, ext_end, reads,
                                orig_start, orig_end,
                                sgRNA, sgRNA_RC, threshold)
        if result:
            es, ee, rd, ms, me, mm, st = result
            print(f"{chrom}\t{es}\t{ee}\t{rd}\t{ms}\t{me}\t{mm}\t{st}")


if __name__ == "__main__":
    main()
