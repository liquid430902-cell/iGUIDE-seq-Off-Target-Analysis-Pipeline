# iGUIDE-seq Off-Target Analysis Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

> A complete bioinformatics pipeline for genome-wide off-target detection using **iGUIDE-seq** and **GUIDE-seq**, with **bulge-aware** Smith-Waterman alignment as a supplementary module.

## Overview

This pipeline implements the full iGUIDE-seq analysis workflow (Step 0-4) described by [Nobles et al., 2019](https://doi.org/10.1186/s13059-019-1625-3), plus an additional **bulge-aware** off-target detection module inspired by [Yaish & Orenstein, 2024](https://doi.org/10.1093/nar/gkae427). It was validated using the VEGFA site 2 benchmark dataset from Nobles et al. (2019), comparing iGUIDE-seq (12 samples, 3 donors x 4 replicates) against GUIDE-seq (12 samples, 3 donors x 4 replicates) and mock controls (4 samples).

### Key Results

| Metric | GUIDE-seq | iGUIDE-seq |
|:---|:---:|:---:|
| Peaks per sample | ~700-850 | ~5,500-12,000 |
| Cross-donor consensus sites | 115 | 189 |
| Shared consensus sites | - | 104 |
| iGUIDE-specific sites | - | 85 (42.5%) |
| Bulge sites found (bulge-aware) | - | 151 (17.5% of strict peaks) |
| Bulge capture rate (ungapped) | - | 71% |
| Bulge sites missed (underestimated) | - | 29% |

## Repository Structure

```
iguide-offtarget-analysis/
├── config/
│   └── params.sh              # Centralized parameter configuration
├── scripts/                   # Shell pipeline scripts (run in order)
│   ├── 01_cutadapt.sh         # Step 1: Adapter trimming
│   ├── 02_bwa.sh              # Step 2: Alignment to reference genome
│   ├── 03_peak_calling.sh     # Step 3: dsODN integration peak calling
│   ├── 04_offtarget.sh        # Step 4: Off-target identification
│   └── 05_bulge_analysis.sh   # Step 5: Bulge-aware alignment
├── src/                       # Python modules
│   ├── offtarget_align.py     # Sliding-window ungapped alignment
│   ├── bulge_sw_strict.py     # Smith-Waterman bulge-aware alignment
│   └── summarize_bulge.py     # Cross-sample bulge summary
├── data/
│   ├── raw/                   # Input FASTQ files (*.fastq.gz)
│   ├── reference/             # BWA-indexed reference genome (*.fa)
│   ├── peak/                  # Pre-computed peak BED files (optional)
│   └── donor_groups.tsv       # Sample-to-donor mapping for clustering
├── results/                   # Analysis outputs (auto-created)
│   ├── 01_trimmed/            # Trimmed FASTQ files
│   ├── 02_bam/                # Aligned and sorted BAM files
│   ├── 03_peaks/              # Peak BED files (filtered)
│   ├── 04_offtarget/          # Candidate and consensus off-target sites
│   └── 05_bulge/              # Bulge-aware alignment results
├── figures/                   # Generated figures (auto-created)
├── paper.md                   # Full paper (Markdown, Chinese)
└── README.md                  # This file
```

## Prerequisites

### Software Dependencies

| Tool | Version | Purpose |
|:---|:---:|:---|
| [cutadapt](https://cutadapt.readthedocs.io/) | >= 4.0 | Adapter trimming |
| [bwa](http://bio-bwa.sourceforge.net/) | >= 0.7.17 | Read alignment |
| [samtools](http://www.htslib.org/) | >= 1.15 | BAM processing |
| [bedtools](https://bedtools.readthedocs.io/) | >= 2.30 | BED manipulation |
| Python | >= 3.8 | Analysis scripts |

### Python Packages

```bash
pip install matplotlib seaborn pandas numpy
```

### Reference Genome

Download and index the GRCh38/hg38 reference genome:

```bash
# Download
mkdir -p data/reference
cd data/reference
wget https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
gunzip GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz

# Index for BWA
bwa index GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
samtools faidx GCA_000001405.15_GRCh38_no_alt_analysis_set.fna
```

Then set the path in `config/params.sh`:

```bash
export REF_GENOME="./data/reference/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
```

## Input Data

### Raw FASTQ Files

Place paired-end FASTQ files in `data/raw/` with the naming convention:

```
data/raw/
  ├── {SAMPLE}_1.fastq.gz
  └── {SAMPLE}_2.fastq.gz
```

The pipeline automatically discovers and processes all `*_1.fastq.gz` / `*_2.fastq.gz` pairs in this directory.

### Donor Group File (Optional)

For Step 4 donor clustering, create `data/donor_groups.tsv`:

```tsv
# donor_key	sample1	sample2	sample3	sample4
iGUIDE_GTSP2625	SRR8217356	SRR8217357	SRR8217360	SRR8217361
iGUIDE_GTSP2626	SRR8217421	SRR8217422	SRR8217423	SRR8217424
```

If this file is not provided, Step 4 will complete per-sample alignment but skip donor-level clustering.

## Quick Start

```bash
# 1. Clone the repository
git clone https://github.com/YOUR_USERNAME/iguide-offtarget-analysis.git
cd iguide-offtarget-analysis

# 2. Edit configuration
vim config/params.sh

# 3. Run the pipeline (execute in order)
bash scripts/01_cutadapt.sh iguide   # or "guide" for GUIDE-seq
bash scripts/02_bwa.sh
bash scripts/03_peak_calling.sh
bash scripts/04_offtarget.sh
bash scripts/05_bulge_analysis.sh
```

## Pipeline Steps

### Step 1: Adapter Trimming (`scripts/01_cutadapt.sh`)

Trims the dsODN+reporter sequence from the 5' end of R2 reads.

| Parameter | Default | Description |
|:---|:---:|:---|
| `--minimum-length` | 20 | Discard reads shorter than 20 bp after trimming |
| `--discard-untrimmed` | on | Remove reads without adapter (filters mispriming) |

**Input**: `data/raw/*_{1,2}.fastq.gz`

**Output**: `results/01_trimmed/*_{1,2}_trimmed.fastq.gz`

### Step 2: Read Alignment (`scripts/02_bwa.sh`)

Aligns trimmed reads to the reference genome using BWA-MEM.

| Parameter | Default | Description |
|:---|:---:|:---|
| `-t` | 4 | Number of alignment threads |
| `-M` | on | Mark shorter split hits as secondary |

**Input**: `results/01_trimmed/*_trimmed.fastq.gz`

**Output**: `results/02_bam/*.sorted.bam` + `.bai` + `.flagstat.txt`

### Step 3: Peak Calling (`scripts/03_peak_calling.sh`)

Identifies dsODN integration peaks from aligned BAM files.

| Parameter | Default | Description |
|:---|:---:|:---|
| MAPQ threshold | 20 | Minimum mapping quality |
| Proper pair | required | Only properly paired R2 reads |
| Exclude | sec/sup | Exclude secondary and supplementary alignments |
| Merge distance | 10 bp | Merge nearby breakpoints |
| Reads cutoff | 5 | Minimum reads per peak |

**Input**: `results/02_bam/*.sorted.bam`

**Output**: `results/03_peaks/*_peaks_filtered.bed` (BED4: chrom start end reads)

### Step 4: Off-Target Identification (`scripts/04_offtarget.sh`)

Performs sliding-window ungapped alignment of the sgRNA to peak-flanking sequences and clusters sites by donor.

| Parameter | Default | Description |
|:---|:---:|:---|
| Slop | 25 bp | Sequence extraction around peak |
| Mismatch threshold | 6 | Maximum mismatches allowed |
| Donor cluster dist | 30 bp | Clustering window |
| Min replicates | 3 | Minimum replicates for high-confidence |

**Input**: `results/03_peaks/*_peaks_filtered.bed`

**Output**:
- `results/04_offtarget/*_candidates.bed` (per-sample)
- `results/04_offtarget/consensus_*.bed` (per-donor, high-confidence)

### Step 5: Bulge-Aware Analysis (`scripts/05_bulge_analysis.sh`)

Runs Smith-Waterman local alignment with bulge tolerance and generates cross-sample summary.

| Parameter | Default | Description |
|:---|:---:|:---|
| SW match | +1 | Match score |
| SW mismatch | -1 | Mismatch penalty |
| SW gap | -3 | Gap penalty |
| Max total edits | 6 | Maximum (mismatches + bulges) |
| Max SDR mismatches | 2 | Maximum mismatches in seed region |
| Max bulges | 1 | Maximum RNA/DNA bulges |
| Min match length | 17 | Minimum match length |

**Input**: `results/03_peaks/*_peaks_filtered.bed`

**Output**:
- `results/05_bulge/*_bulge.tsv` (per-sample bulge sites)
- Console summary with cross-sample consistency

## Configuration

All tunable parameters are centralized in `config/params.sh`. Source it before running individual scripts:

```bash
source config/params.sh
```

Or set parameters via environment variables (they override defaults):

```bash
export SGRNA="GACCCCCTCCACCCCGCCTC"
export CUTOFF_READS=5
export CUTOFF_MISMATCH=6
bash scripts/03_peak_calling.sh
```

## Parameter Quick Reference

| Parameter | File | Description |
|:---|:---:|:---|
| `REF_GENOME` | `config/params.sh` | Path to BWA-indexed reference genome |
| `SGRNA` | `config/params.sh` | 20nt sgRNA spacer sequence |
| `IGUIDE_ADAPTER` | `config/params.sh` | iGUIDE dsODN+reporter (34nt) |
| `GUIDE_ADAPTER` | `config/params.sh` | GUIDE-seq dsODN (28nt) |
| `CUTOFF_READS` | `config/params.sh` | Peak filtering threshold |
| `CUTOFF_MISMATCH` | `config/params.sh` | Off-target mismatch threshold |
| `SW_MATCH/MISMATCH/GAP` | `config/params.sh` | Smith-Waterman scoring |
| `BULGE_MAX_*` | `config/params.sh` | Bulge strict-filter parameters |

## Citation

If you use this pipeline in your research, please cite:

- **Tsai et al. (2015)**. GUIDE-seq enables genome-wide profiling of off-target cleavage by CRISPR-Cas nucleases. *Nature Biotechnology*, 33(2), 187-197.
- **Nobles et al. (2019)**. Improved genome-wide off-target detection for CRISPR-Cas9 using the iGUIDE-seq method. *Genome Biology*, 20(1), 14.
- **Yaish & Orenstein (2024)**. Systematic identification of off-target sites with bulges using CRISPR-offinder. *Nucleic Acids Research*, 52(12), 6777-6790.

## License

MIT License. See [LICENSE](LICENSE) for details.

## Acknowledgments

This pipeline was developed as a course project for a bioinformatics class. The VEGFA site 2 benchmark data was originally published by Nobles et al. (2019) and is available from NCBI SRA.
