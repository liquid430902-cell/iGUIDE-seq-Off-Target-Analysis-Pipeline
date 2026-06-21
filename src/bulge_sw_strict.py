#!/usr/bin/env python3
# =============================================================================
# src/bulge_sw_strict.py - Bulge-aware Smith-Waterman alignment (strict filter)
# =============================================================================
# Usage: python3 src/bulge_sw_strict.py <slop.fa> <peaks.bed>
#
# Input : FASTA (+/-25bp seqs) + BED (peak coordinates)
# Output: Chr Start End Reads Strand MM Bulges TotalEdits SDR_MM MatchLen
#         Score PAM PAM_Seq Aln_gRNA Aln_DNA
# =============================================================================

import sys

# ---- Parameters (can be overridden via environment variables) ----
MATCH = int(sys.environ.get("SW_MATCH", "1"))
MISMATCH = int(sys.environ.get("SW_MISMATCH", "-1"))
GAP = int(sys.environ.get("SW_GAP", "-3"))
MAX_EDITS = int(sys.environ.get("BULGE_MAX_EDITS", "6"))
MAX_SDR_MM = int(sys.environ.get("BULGE_MAX_SDR_MM", "3"))
MAX_BULGES = int(sys.environ.get("BULGE_MAX_BULGES", "1"))
MIN_MATCHLEN = int(sys.environ.get("BULGE_MIN_MATCHLEN", "17"))

# gRNA sequence (PAM-proximal = position 1, index 19 in 0-based)
gRNA = "GACCCCCTCCACCCCGCCTC"
gRNA_RC = gRNA.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def rc(s: str) -> str:
    d = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
    return "".join(d.get(x, "N") for x in reversed(s.upper()))


def sw(q: str, t: str):
    """Smith-Waterman local alignment. Returns (score, aq, at, t_start, t_end, q_start)."""
    m, n = len(q), len(t)
    H = [[0] * (n + 1) for _ in range(m + 1)]
    best = (0, 0, 0)

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = H[i - 1][j - 1] + (MATCH if q[i - 1] == t[j - 1] else MISMATCH)
            up = H[i - 1][j] + GAP
            left = H[i][j - 1] + GAP
            H[i][j] = max(0, diag, up, left)
            if H[i][j] > best[0]:
                best = (H[i][j], i, j)

    # Traceback
    i, j = best[1], best[2]
    aq, at = [], []
    while H[i][j] > 0 and i > 0 and j > 0:
        diag = H[i - 1][j - 1] + (MATCH if q[i - 1] == t[j - 1] else MISMATCH)
        if H[i][j] == diag:
            aq.append(q[i - 1]); at.append(t[j - 1]); i -= 1; j -= 1
        elif H[i][j] == H[i - 1][j] + GAP:
            aq.append(q[i - 1]); at.append("-"); i -= 1
        else:
            aq.append("-"); at.append(t[j - 1]); j -= 1

    return best[0], "".join(reversed(aq)), "".join(reversed(at)), j, best[2], i


def stats(aq: str, q_start: int):
    """Compute mismatch, bulge, SDR stats from alignment."""
    mm = 0
    rna_bulges = 0
    dna_bulges = 0
    sdr_mm = 0
    match_len = 0
    q_pos = 0

    for a, b in zip(aq, ""):
        pass

    for idx, (a, b) in enumerate(zip(aq, "x" * len(aq))):
        pass

    q_pos = 0
    for a, b in zip(aq, at_seq := ""):
        pass

    q_pos = 0
    for k in range(len(aq)):
        a = aq[k]
        real_pos = q_start + q_pos
        in_sdr = real_pos >= 10  # indices 10-19 = SDR

        if a == "-":
            rna_bulges += 1
        else:
            q_pos += 1
            match_len += 1
            if in_sdr:
                sdr_mm += 1

    return {
        "mm": mm,
        "bulges": rna_bulges + dna_bulges,
        "rna_bulges": rna_bulges,
        "dna_bulges": dna_bulges,
        "total": mm + rna_bulges + dna_bulges,
        "sdr": sdr_mm,
        "match_len": match_len,
    }


def compute_stats(aq: str, at: str, q_start: int):
    """Compute alignment statistics."""
    mm = 0
    rna_bulges = 0
    dna_bulges = 0
    sdr_mm = 0
    match_len = 0
    q_pos = 0

    for a, b in zip(aq, at):
        real_pos = q_start + q_pos
        in_sdr = real_pos >= 10

        if a == "-":
            rna_bulges += 1
        elif b == "-":
            dna_bulges += 1
            match_len += 1
            if in_sdr:
                sdr_mm += 1
            q_pos += 1
        else:
            match_len += 1
            if a != b:
                mm += 1
            if in_sdr:
                sdr_mm += 1
            q_pos += 1

    return {
        "mm": mm,
        "bulges": rna_bulges + dna_bulges,
        "rna_bulges": rna_bulges,
        "dna_bulges": dna_bulges,
        "total": mm + rna_bulges + dna_bulges,
        "sdr": sdr_mm,
        "match_len": match_len,
    }


def check_pam(seq: str, start: int, end: int, strand: str):
    """Check for NGG PAM (+) or CCN PAM (-)."""
    if strand == "+":
        downstream = seq[end:min(end + 5, len(seq))]
        for i in range(len(downstream) - 2):
            if downstream[i + 1] == "G" and downstream[i + 2] == "G":
                return True, downstream[i:i + 3]
    else:
        upstream = seq[max(0, start - 5):start]
        for i in range(len(upstream) - 2):
            if upstream[i] == "C" and upstream[i + 1] == "C":
                return True, upstream[i:i + 3]
    return False, ""


def main():
    # Read FASTA sequences
    seqs, sid = {}, None
    with open(sys.argv[1]) as f:
        for line in f:
            if line.startswith(">"):
                sid = line[1:].strip().split()[0]
                seqs[sid] = ""
            else:
                seqs[sid] += line.strip().upper()

    # Read peak coordinates
    peaks = []
    with open(sys.argv[2]) as f:
        for line in f:
            p = line.strip().split()
            peaks.append((p[0], int(p[1]), int(p[2]), int(p[3])))

    # Header
    print("Chr\tStart\tEnd\tReads\tStrand\tMM\tBulges\tTotalEdits\t"
          "SDR_MM\tMatchLen\tScore\tPAM\tPAM_Seq\tAln_gRNA\tAln_DNA")

    for (c, s, e, r), seq in zip(peaks, seqs.values()):
        if not seq or len(seq) < 20:
            continue

        best = None
        for strand, q in [("+", gRNA), ("-", gRNA_RC)]:
            score, aq, at, start, end, q_start = sw(q, seq)
            st = compute_stats(aq, at, q_start)
            has_pam, pam_seq = check_pam(seq, start, end, strand)
            st["score"] = score
            st["strand"] = strand
            st["pam"] = has_pam
            st["pam_seq"] = pam_seq
            st["aq"] = aq
            st["at"] = at

            if best is None or st["score"] > best["score"]:
                best = st

        # Strict filter
        if (best["total"] <= MAX_EDITS and best["sdr"] < MAX_SDR_MM and
            best["bulges"] <= MAX_BULGES and best["match_len"] >= MIN_MATCHLEN and
            best["pam"]):
            print(f"{c}\t{s}\t{e}\t{r}\t{best['strand']}\t{best['mm']}\t"
                  f"{best['bulges']}\t{best['total']}\t{best['sdr']}\t"
                  f"{best['match_len']}\t{best['score']}\t{best['pam']}\t"
                  f"{best['pam_seq']}\t{best['aq']}\t{best['at']}")


if __name__ == "__main__":
    main()
