# PhaserX: Haplotype Phaser and Analysis Pipeline

A comprehensive pipeline for somatic variant phasing, haplotype reconstruction, and allele-specific analysis from sequencing data.

## Overview

PhaserX is a complete pipeline for analyzing somatic variants and reconstructing haplotypes from tumor sequencing data. It integrates multiple variant callers, performs read-based phasing, generates allele databases, and produces phased diploid haplotypes.

### Pipeline Steps

1. **Preprocessing** - Generates variant matrix from VCF files
2. **Seed Generation** - Haplotype-aware variant grouping using BFS
3. **Allele DB** - Generates allele sequence database from reference genome
4. **Scoring** - Runs HAPLOscan for allele scoring
5. **Annotation** - Integrates HAPLOscan results with allele info
6. **Diploid** - Selects best diploid haplotype pairs

## Installation

### Prerequisites

- Python 3.8 or higher
- HAPLOscan executable (for step 4)
- Reference genome FASTA file
- Indexed BAM file

### Install from source

```bash
# Clone the repository
git clone https://github.com/peter-sona/phaserX.git
cd phaserX

# Install using pip
pip install -e .

# Or install with dependencies
pip install -r requirements.txt
pip install -e .
