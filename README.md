# FungalTeloExtender

**An integrated toolkit for accurate telomere motif identification and extension in fungal genomes using long-read sequencing data**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Python 3.8+](https://img.shields.io/badge/Python-3.8%2B-brightgreen.svg)](https://www.python.org/)
[![Version](https://img.shields.io/badge/Version-1.0.3-orange.svg)]()

## Table of Contents

- [Overview](#overview)
- [Features](#features)
- [Architecture](#architecture)
- [Installation](#installation)
- [Quick Start](#quick-start)
- [Usage](#usage)
  - [FungalTeloExtender (Main Pipeline)](#fungalteloextender-main-pipeline)
  - [TelomereMotifIdentifier_ONT (Standalone)](#telomeremotifidentifier_ont-standalone)
  - [TelomereMotifIdentifier_Genome (Standalone)](#telomeremotifidentifier_genome-standalone)
  - [TelomereMotifIdentifier_Tidk_Explore (Standalone)](#telomeremotifidentifier_tidk_explore-standalone)
  - [TelomereTrimmer](#telomeretrimmer)
  - [TelomereExtensionVisualizer](#telomereextensionvisualizer)
- [Motif Identification Priority System](#motif-identification-priority-system)
- [Known Fungal Telomere Database](#known-fungal-telomere-database)
- [Output Files](#output-files)
- [Citation](#citation)
- [License](#license)

## Overview

Telomeres are tandem repeats at the ends of eukaryotic chromosomes and are essential for genome stability. Fungal telomere motifs are remarkably diverse (6–23 bp), yet existing tools for their identification have not been specifically designed for this diversity. FungalTeloExtender is the first toolkit specifically developed for fungal telomere-to-telomere (T2T) genome assembly, comprehensively addressing the challenges of telomere motif identification, extension, and subtelomeric noise removal.

FungalTeloExtender integrates three complementary algorithms (ONT, Genome, and Tidk_explore) for *de novo* telomere motif detection and extends telomeric regions using long-read sequencing data (Oxford Nanopore Technologies or PacBio). The toolkit also includes TelomereTrimmer for subtelomeric noise cleaning and TelomereExtensionVisualizer for multidimensional result visualization.

## Features

- **Three complementary motif identification algorithms**: ONT (TRF + read terminus validation), Genome (chromosome terminus scanning), and Tidk_explore (external tidk wrapper), each optimized for distinct data types and research scenarios.
- **Four-level motif priority system**: Dynamically selects the optimal telomere motif from user-provided input, algorithm discovery, known database matching, or default fallback.
- **Long-read telomere extension**: Extends incomplete telomeric regions using ONT/PacBio long reads through read mapping, telomere-read enrichment, local assembly (Flye), and optional WGS polishing.
- **Subtelomeric noise removal**: TelomereTrimmer removes erroneous sequences beyond telomeric arrays, ensuring telomere repeats are positioned at the true chromosome ends.
- **Comprehensive visualization**: TelomereExtensionVisualizer generates heatmap-based telomere extension maps with motif density profiles for before-and-after comparison.
- **Built-in fungal telomere database**: Curated reference database of known fungal telomere motifs for validation and fallback.
- **Modular design**: Each submodule can be called independently or integrated into the full workflow.
- **Flexible input support**: Accepts both gzip-compressed and uncompressed FASTA/FASTQ files.

## Architecture

FungalTeloExtender consists of four core modules:

```
FungalTeloExtender/
├── FungalTeloExtender.py                    # Main pipeline (integrates all modules)
├── TelomereMotifIdentifier_ONT.py           # ONT algorithm (standalone)
├── TelomereMotifIdentifier_Genome.py        # Genome algorithm (standalone)
├── TelomereMotifIdentifier_Tidk_Explore.py  # Tidk_explore algorithm (standalone)
├── Trim_telomere.py                         # TelomereTrimmer
└── Telomere_extension_visualizer.py         # TelomereExtensionVisualizer
```

**Workflow**:

```
Input (Genome FASTA + Long Reads FASTQ)
    │
    ├── Step 1: Telomere Motif Identification (ONT / Genome / Tidk_explore)
    │
    ├── Step 2: Read Alignment & Telomere-Read Enrichment (minimap2)
    │
    ├── Step 3: Local Assembly (Flye) & Optional WGS Polishing
    │
    ├── Step 4: Telomere Trimming (TelomereTrimmer)
    │
    └── Step 5: Visualization (TelomereExtensionVisualizer)
    
Output (Extended Genome FASTA + Reports + Figures)
```

## Installation

### Prerequisites

**Required software:**

| Software | Purpose | Installation |
|----------|---------|-------------|
| Python ≥ 3.8 | Runtime environment | [python.org](https://www.python.org/) |
| minimap2 | Read alignment | `conda install -c bioconda minimap2` |
| samtools | BAM processing | `conda install -c bioconda samtools` |

**Optional software:**

| Software | Purpose | Installation |
|----------|---------|-------------|
| trf (Tandem Repeats Finder) | Tandem repeat detection | `conda install -c bioconda trf` |
| Flye | Local assembly | `conda install -c bioconda flye` |
| racon | Long-read polishing | `conda install -c bioconda racon` |
| bcftools | Short-read polishing | `conda install -c bioconda bcftools` |
| medaka | ONT-specific polishing | `pip install medaka` |
| tidk | Tidk_explore motif identification | `cargo install tidk` or `conda install -c bioconda tidk` |

**Python dependencies (for visualization):**

```bash
pip install matplotlib numpy pandas
```

### Install via Conda (recommended)

```bash
# Create a dedicated environment
conda create -n fungaltelo python=3.10
conda activate fungaltelo

# Install required dependencies
conda install -c bioconda minimap2 samtools trf flye racon

# Install optional dependencies
conda install -c bioconda tidk bcftools
pip install matplotlib numpy pandas

# Clone the repository
git clone https://github.com/your-repo/FungalTeloExtender.git
cd FungalTeloExtender
```

### Verify installation

```bash
python FungalTeloExtender.py --help
```

## Quick Start

```bash
# Basic usage (default: ONT algorithm for motif identification)
python FungalTeloExtender.py \
    -g genome.fasta \
    -r reads.fastq \
    -o output_dir/

# With a known motif (skips motif discovery)
python FungalTeloExtender.py \
    -g genome.fasta \
    -r reads.fastq \
    -o output_dir/ \
    -m TTAGGG --skip-trf

# Post-extension trimming
python Trim_telomere.py \
    -i output_dir/extended_genome.fasta \
    -o output_dir/trimmed_genome.fasta \
    -m TTAGGG

# Visualization
python Telomere_extension_visualizer.py \
    -b genome.fasta \
    -a output_dir/trimmed_genome.fasta \
    -d output_dir/extension_stats.tsv \
    -o telomere_extension.png
```

## Usage

### FungalTeloExtender (Main Pipeline)

The main pipeline integrates motif identification, telomere extension, and quality control into a single command.

```bash
python FungalTeloExtender.py -g <genome> -r <reads> -o <output_dir> [options]
```

**Required arguments:**

| Argument | Description |
|----------|-------------|
| `-g, --genome` | Input genome file (FASTA, supports .gz) |
| `-r, --reads` | ONT/PacBio long reads (FASTQ, supports .gz) |
| `-o, --output` | Output directory |

**Motif identification arguments:**

| Argument | Description |
|----------|-------------|
| `-m, --motif` | Known telomere motif (Priority 1, e.g., `AACCCT`) |
| `--motif_identify_with_ONT` | Use ONT algorithm: TRF + read terminus validation (default) |
| `--motif_identify_with_genome` | Use Genome algorithm: chromosome terminus scanning |
| `--use-tidk-explore` | Use tidk explore algorithm (v1.0.3) |

**tidk explore arguments (effective only with `--use-tidk-explore`):**

| Argument | Default | Description |
|----------|---------|-------------|
| `--tidk-length` | None | Fixed repeat unit length |
| `--tidk-minimum` | 5 | Minimum repeat unit length |
| `--tidk-maximum` | 12 | Maximum repeat unit length |
| `--tidk-threshold` | 100 | Repeat position threshold |
| `--tidk-distance` | 0.01 | Chromosome terminus distance ratio |

**Optional arguments:**

| Argument | Default | Description |
|----------|---------|-------------|
| `--wgs` | None | WGS short reads for polishing (FASTQ) |
| `--extract-length` | 100000 | Chromosome terminus extraction length (bp) |
| `--min-overlap` | 300 | Minimum overlap length between reads and terminus (bp) |
| `--min-identity` | 0.80 | Minimum alignment identity |
| `--min-period` | 6 | TRF minimum repeat unit length |
| `--max-period` | 12 | TRF maximum repeat unit length |
| `--min-repeat` | 10 | TRF minimum repeat count |
| `--min-telomere-repeats` | 2 | Minimum telomere repeat count in reads |
| `-t, --threads` | 4 | Number of CPU threads |
| `--read-type` | nano-raw | Read type (`nano-raw`, `nano-hq`, `pacbio-raw`, `pacbio-hifi`) |
| `--skip-trf` | False | Skip TRF screening (use with `-m`) |
| `--enable-replacement` | False | Enable terminus replacement feature |
| `-v, --verbose` | False | Show detailed debug information |

**Examples:**

```bash
# ONT algorithm (default)
python FungalTeloExtender.py -g genome.fasta -r reads.fastq -o output/

# Genome algorithm
python FungalTeloExtender.py -g genome.fasta -r reads.fastq -o output/ \
    --motif_identify_with_genome

# tidk explore algorithm with custom parameters
python FungalTeloExtender.py -g genome.fasta -r reads.fastq -o output/ \
    --use-tidk-explore --tidk-minimum 5 --tidk-maximum 12 --tidk-threshold 100

# Known motif with WGS polishing
python FungalTeloExtender.py -g genome.fasta -r reads.fastq -o output/ \
    -m AACCCT --skip-trf --wgs wgs_reads.fastq
```

### TelomereMotifIdentifier_ONT (Standalone)

Identifies telomere motifs from long-read data using Tandem Repeats Finder (TRF) screening followed by read terminus frequency validation.

```bash
python TelomereMotifIdentifier_ONT.py -r <reads> -o <output_dir> [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `-r, --reads` | *required* | ONT/PacBio long reads (FASTQ, supports .gz) |
| `-o, --output` | *required* | Output directory |
| `--min-period` | 6 | Minimum repeat unit length |
| `--max-period` | 12 | Maximum repeat unit length |
| `--min-repeat` | 10 | Minimum repeat count |
| `--terminus-check-size` | 300 | Read terminus validation region size (bp) |
| `--skip-trf` | False | Skip TRF screening |

**Algorithm workflow:**
1. Screen reads containing tandem repeats using TRF (period range: `min-period` to `max-period`)
2. Collect candidate motifs from TRF results (sorted by occurrence count)
3. Validate candidate motif frequency at all tandem read termini
4. Output candidate motifs ranked by terminus validation score

### TelomereMotifIdentifier_Genome (Standalone)

Identifies telomere motifs by scanning the terminal regions of genome assembly chromosomes.

```bash
python TelomereMotifIdentifier_Genome.py -g <genome> -o <output_dir> [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `-g, --genome` | *required* | Input genome file (FASTA) |
| `-o, --output` | *required* | Output directory |
| `--min-period` | 5 | Minimum repeat unit length |
| `--max-period` | 12 | Maximum repeat unit length |
| `--min-repeat` | 10 | Minimum consecutive repeat count |
| `--end-region` | 10000 | Chromosome terminal scanning region size (bp) |

### TelomereMotifIdentifier_Tidk_Explore (Standalone)

A wrapper script for calling the external `tidk explore` tool.

```bash
python TelomereMotifIdentifier_Tidk_Explore.py <fasta_file> [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `fasta_file` | *required* | Input FASTA file |
| `-l, --length` | None | Fixed substring length |
| `-m, --minimum` | 5 | Minimum substring length |
| `-x, --maximum` | 12 | Maximum substring length |
| `-t, --threshold` | 100 | Repeat position threshold |
| `--distance` | 0.01 | Distance from chromosome end as proportion |
| `-o, --output` | auto | Output TSV file |
| `--dry-run` | False | Print command without executing |

### TelomereTrimmer

Trims extended genomes to ensure telomere motifs are located at the true chromosome ends, removing subtelomeric noise or non-telomeric sequences beyond the telomeric array.

```bash
python Trim_telomere.py -i <input> -o <output> -m <motif> [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `-i, --input` | *required* | Input genome FASTA (extended genome) |
| `-o, --output` | *required* | Output trimmed genome FASTA |
| `-m, --motif` | *required* | Telomere repeat motif (e.g., `TTAGGG`) |
| `-c, --config` | None | Config file for per-chromosome trimming strategy |
| `-w, --window` | 10000 | Terminal search window size (bp) |
| `-n, --min-repeats` | 3 | Minimum repeats to define a telomeric region |
| `--no-trim-5prime` | False | Do not trim 5′ ends |
| `--no-trim-3prime` | False | Do not trim 3′ ends |
| `-r, --report` | None | Output detailed report file (TSV) |

### TelomereExtensionVisualizer

Generates heatmap-based visualization of telomere extension results, displaying telomere motif density before and after extension for each chromosome terminus.

```bash
python Telomere_extension_visualizer.py -b <before> -a <after> -d <data> -o <output> [options]
```

| Argument | Default | Description |
|----------|---------|-------------|
| `-b, --before` | *required* | Genome FASTA before extension |
| `-a, --after` | *required* | Genome FASTA after extension |
| `-d, --data` | *required* | Extension statistics file (TSV) |
| `-o, --output` | *required* | Output figure file (PNG/PDF/SVG) |
| `-l, --view-length` | 20000 | Length of original sequence to display (bp) |
| `-c, --chromosomes` | None | Specific chromosomes to display |
| `--summary` | False | Generate summary figure |

## Motif Identification Priority System

FungalTeloExtender employs a four-level priority system to ensure accurate motif selection:

| Priority | Source | Description |
|----------|--------|-------------|
| **1 (Highest)** | User-provided (`-m`) | Directly used without discovery; highest confidence |
| **2** | Algorithm discovery | One of three algorithms: ONT, Genome, or Tidk_explore |
| **3** | Known database | Matched against the built-in fungal telomere motif database |
| **4 (Lowest)** | Default fallback | Uses `TTAGGG` as last resort to ensure pipeline completion |

## Known Fungal Telomere Database

The built-in database includes experimentally validated telomere motifs:

| Motif | Length | Species |
|-------|--------|---------|
| TTAGGG | 6 bp | *Neurospora crassa*, *Magnaporthe oryzae*, most filamentous fungi |
| TTAGGC | 6 bp | *Aspergillus fumigatus*, *A. niger*, *A. nidulans* |
| TTTAGGG | 7 bp | Plant-type, some fungi |
| TCTGGGTG | 8 bp | *Candida albicans* |
| TTAGTCAGGG | 10 bp | *Yarrowia lipolytica* |
| GGTGTACGGATGTCTAACTTCTT | 23 bp | *Candida glabrata* |

## Output Files

The main pipeline generates the following output files:

| File | Description |
|------|-------------|
| `extended_genome.fasta` | Extended genome assembly |
| `extension_summary.tsv` | Summary statistics of all extensions |
| `telomere_motif_report.json` | Identified telomere motif and supporting evidence |
| `trimmed_genome.fasta` | Trimmed extended genome (after TelomereTrimmer) |
| `trimming_report.tsv` | Trimming statistics report |
| `telomere_extension.png` | Visualization of extension results |

## Citation

If you use FungalTeloExtender in your research, please cite:

> Liu G, Li J, Yang M, He X, Liu Y, Zhang L, Dai L, Qi P, Qiao T, and Huo W. FungalTeloExtender: An integrated toolkit for accurate telomere motif identification and extension in fungal genomes using long-read sequencing data. *Bioinformatics*, 2025.

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

## Contact

For questions, bug reports, or feature requests, please contact:

- **Corresponding author**: Wenyan Huo (huowenyanabace@gmail.com)
- **Affiliation**: Fungal Research Center, Shaanxi Provincial Institute of Microbiology, Xi'an, China
