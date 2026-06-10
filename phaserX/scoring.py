#!/usr/bin/env python3

"""
Step4: HAPLOscan Execution (Allele Scoring)
"""

import argparse
import os
import re
import sys
import subprocess
import logging
from datetime import datetime
from typing import List, Dict, Optional, Tuple

logger = logging.getLogger(__name__)


def extract_seed_number(seed_name: str) -> int:
    """Extract numeric value from seed directory name."""
    m = re.search(r'(?<=_seed)\d+', seed_name)
    if m:
        return int(m.group())
    m = re.search(r'SEED(\d+)', seed_name, re.IGNORECASE)
    if m:
        return int(m.group(1))
    numbers = re.findall(r'\d+', seed_name)
    if numbers:
        return int(numbers[0])
    return float("inf")


def build_haploscan_command(haploscan_path: str, tumor_bam: str, gene_name: str, 
                           db_file: str, exon_file: str, range_file: str,
                           threads: int, score_cutoff: int, score_const: int, 
                           read_cutoff: int, output_file: str) -> str:
    """Build the HAPLOscan command line string."""
    command = (
        f'"{haploscan_path}" '
        f'-b "{tumor_bam}" '
        f'-g {gene_name} '
        f'-d "{db_file}" '
        f'-x "{exon_file}" '
        f'-a "{range_file}" '
        f'-t {threads} '
        f'--hg 38 '
        f'--score-cutoff {score_cutoff} '
        f'--score-const {score_const} '
        f'--read-cutoff {read_cutoff} '
        f'--debug '
        f'> "{output_file}"'
    )
    return command


def process_seed(seed_id: str, seed_path: str, tumor_bam: str, gene_name: str,
                haploscan_path: str, threads: int, score_cutoff: int,
                score_const: int, read_cutoff: int) -> Dict:
    """Process a single seed."""
    logger.info(f"Processing seed: {seed_id}")
    dir_path = os.path.join(seed_path, seed_id)
    
    if not os.path.isdir(dir_path):
        return {"seed_id": seed_id, "status": "skipped", "reason": "directory_not_found"}
    
    db_files = [f for f in os.listdir(dir_path) if f.endswith(".db")]
    exon_files = [f for f in os.listdir(dir_path) if f.endswith("_exon.tsv")]
    range_files = [f for f in os.listdir(dir_path) if f.endswith("_range.tsv")]
    
    if len(db_files) != 1 or len(exon_files) != 1 or len(range_files) != 1:
        return {"seed_id": seed_id, "status": "skipped", "reason": "missing_files"}
    
    out_dir = os.path.join(dir_path, "haploscan")
    os.makedirs(out_dir, exist_ok=True)
    output_file = os.path.join(out_dir, f"{seed_id}_haploscan.txt")
    
    command = build_haploscan_command(
        haploscan_path, tumor_bam, gene_name,
        os.path.join(dir_path, db_files[0]),
        os.path.join(dir_path, exon_files[0]),
        os.path.join(dir_path, range_files[0]),
        threads, score_cutoff, score_const, read_cutoff, output_file
    )
    
    try:
        result = subprocess.run(command, shell=True, executable='/bin/bash',
                               capture_output=True, text=True)
        
        if result.returncode != 0:
            logger.error(f"HAPLOscan failed for seed {seed_id}: {result.stderr}")
            return {"seed_id": seed_id, "status": "failed", "reason": "command_error"}
        
        return {"seed_id": seed_id, "status": "success", "output_file": output_file}
    except Exception as e:
        logger.error(f"Error for seed {seed_id}: {e}")
        return {"seed_id": seed_id, "status": "failed", "reason": str(e)}


def run_scoring(args):
    """Main scoring function."""
    logger.info("="*80)
    logger.info("Step4: HAPLOscan Execution (Allele Scoring)")
    logger.info("="*80)
    logger.info(f"Sample path: {args.samplepath}")
    logger.info(f"Gene: {args.gene}")
    logger.info(f"Tumor BAM: {args.bamfile}")
    logger.info(f"HAPLOscan path: {args.haplo_path}")
    
    if not os.path.exists(args.bamfile):
        logger.error(f"BAM file not found: {args.bamfile}")
        sys.exit(1)
    if not os.path.exists(args.haplo_path):
        logger.error(f"HAPLOscan not found: {args.haplo_path}")
        sys.exit(1)
    
    seed_path = os.path.join(args.samplepath, args.gene)
    if not os.path.isdir(seed_path):
        logger.error(f"Seed path not found: {seed_path}")
        sys.exit(1)
    
    seed_dirs = [d for d in os.listdir(seed_path) 
                if os.path.isdir(os.path.join(seed_path, d)) and not d.startswith('.')]
    seed_list = sorted(seed_dirs, key=extract_seed_number)
    logger.info(f"Found {len(seed_list)} seed(s) to process")
    
    for seed_id in seed_list:
        process_seed(seed_id, seed_path, args.bamfile, args.gene, args.haplo_path,
                    args.threads, args.score_cutoff, args.score_const, args.read_cutoff)
    
    logger.info("Step4 completed")