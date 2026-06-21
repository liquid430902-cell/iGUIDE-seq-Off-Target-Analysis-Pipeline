#!/bin/bash
# =============================================================================
# config/params.sh - Centralized parameter configuration
# =============================================================================
# Edit the variables below to match your environment, then source this file:
#   source config/params.sh
# =============================================================================

# --- Reference Genome ---
# Path to BWA-indexed hg38 reference genome (change to your path)
export REF_GENOME="${REF_GENOME:-./data/reference/hg38.fa}"

# --- Target Information ---
export SGRNA="GACCCCCTCCACCCCGCCTC"           # 20nt sgRNA spacer
export TARGET_SITE="VEGFA_site2"               # Target site name
export ON_TARGET_CHR="chr6"
export ON_TARGET_START="43770843"
export ON_TARGET_END="43770865"

# --- iGUIDE Adapter Sequence ---
# dsODN negative strand + iGUIDE reporter (34nt: 28nt dsODN + 6nt reporter)
export IGUIDE_ADAPTER="TTGAGTTGTCATATGTTAATAACGGTATACGCGA"
# GUIDE-seq adapter only (28nt dsODN)
export GUIDE_ADAPTER="TTGAGTTGTCATATGTTAATAACGGTAT"

# --- Analysis Parameters ---
export CUTOFF_READS=5          # Minimum reads per peak
export CUTOFF_MISMATCH=6       # Maximum mismatches for off-target
export DONOR_CLUSTER_DIST=30   # Donor clustering window (bp)
export MIN_REPLICATES=3        # Minimum replicates for high-confidence
export MIN_DONORS=3            # Minimum donors for consensus
export SLOP=25                 # bp extension around peaks for sequence extraction

# --- Bulge-aware Smith-Waterman Parameters ---
export SW_MATCH=1
export SW_MISMATCH=-1
export SW_GAP=-3
export BULGE_MAX_EDITS=6
export BULGE_MAX_SDR_MM=3
export BULGE_MAX_BULGES=1
export BULGE_MIN_MATCHLEN=17

# --- Thread Count ---
export THREADS=4
