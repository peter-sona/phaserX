"""
phaserX: Haplotype Phaser and Analysis Pipeline

A comprehensive pipeline for somatic variant phasing, haplotype reconstruction,
and allele-specific analysis from sequencing data.
"""

__version__ = "1.0.0"
__author__ = "Peter"

from phaserX.preprocessing import run_preprocessing
from phaserX.seed_generation import run_seed_generation
from phaserX.allele_db import run_allele_db
from phaserX.scoring import run_scoring
from phaserX.annotation import run_annotation
from phaserX.diploid import run_diploid

__all__ = [
    "run_preprocessing",
    "run_seed_generation", 
    "run_allele_db",
    "run_scoring",
    "run_annotation",
    "run_diploid",
]
