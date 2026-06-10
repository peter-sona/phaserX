#!/usr/bin/env python3

"""
Step5: Integrating Haploscan Results With Allele Info
"""

import argparse
import sys
import re
import logging
from pathlib import Path
from datetime import datetime
from typing import List, Dict, Tuple, Optional, Any
import pandas as pd

logger = logging.getLogger(__name__)


def extract_seed_number(path: Path) -> int:
    """Extract numeric value from directory name."""
    m = re.search(r"seed(\d+)", path.name, re.IGNORECASE)
    if m:
        return int(m.group(1))
    numbers = re.findall(r'\d+', path.name)
    if numbers:
        return int(numbers[0])
    return float("inf")


def find_section_boundaries(lines: List[str]) -> Tuple[Optional[int], Optional[int]]:
    """Find start and end indices for the ALL Types section."""
    idx_start = None
    idx_end = None
    
    for i, line in enumerate(lines):
        if "====================== ALL Types =======================" in line:
            idx_start = i + 2
        if "====================== Types after filtering using score&coverage =======================" in line:
            idx_end = i - 1
    
    return idx_start, idx_end


def parse_haploscan_lines(lines: List[str]) -> pd.DataFrame:
    """Parse HAPLOscan output lines."""
    allele_ids = []
    scores = []
    coverages = []
    
    for line in lines:
        if "human_ref" in line:
            continue
        
        try:
            left = line.split("|", 1)[0]
        except IndexError:
            continue
        
        parts = left.split("\t", 1)
        if len(parts) != 2:
            continue
        
        allele_id = parts[0].strip()
        metrics = parts[1].strip()
        metrics = re.sub(r"^\tAVE", "", metrics)
        metrics = re.sub(r"\t$", "", metrics)
        metric_parts = metrics.split()
        
        if len(metric_parts) >= 3:
            try:
                allele_ids.append(allele_id)
                scores.append(metric_parts[1])
                coverages.append(metric_parts[2])
            except IndexError:
                continue
    
    if not allele_ids:
        return pd.DataFrame(columns=["id", "score", "coverage"])
    
    return pd.DataFrame({"id": allele_ids, "score": scores, "coverage": coverages})


def process_seed(seed_path: Path, seed_id: str) -> Dict[str, Any]:
    """Process a single seed."""
    logger.info(f"Processing seed: {seed_id}")
    
    haplo_file = seed_path / "haploscan" / f"{seed_id}_haploscan.txt"
    allele_file = seed_path / f"{seed_id}_allele_info.tsv"
    
    if not haplo_file.exists():
        return {"seed_id": seed_id, "status": "skipped", "reason": "missing_haploscan_file"}
    if not allele_file.exists():
        return {"seed_id": seed_id, "status": "skipped", "reason": "missing_allele_info_file"}
    
    with haplo_file.open('r') as f:
        haplo_lines = [line.rstrip("\n") for line in f]
    
    idx_start, idx_end = find_section_boundaries(haplo_lines)
    
    if idx_start is None or idx_end is None or idx_start >= idx_end:
        return {"seed_id": seed_id, "status": "skipped", "reason": "invalid_section_boundaries"}
    
    haplo_df = parse_haploscan_lines(haplo_lines[idx_start:idx_end + 1])
    
    if haplo_df.empty:
        return {"seed_id": seed_id, "status": "skipped", "reason": "no_alleles_parsed"}
    
    allele_df = pd.read_csv(allele_file, sep="\t", dtype=str)
    allele_df["id"] = allele_df["id"].str.replace(r"^.*\*", "", regex=True)
    
    merged_df = haplo_df.merge(allele_df, on="id", how="inner")
    merged_df = merged_df[["id", "vid", "score", "coverage"]]
    
    output_file = seed_path / f"{seed_id}_haploscan_result.tsv"
    merged_df.to_csv(output_file, sep="\t", index=False)
    
    return {"seed_id": seed_id, "status": "success", "output_file": str(output_file), 
            "rows": len(merged_df)}


def run_annotation(args):
    """Main annotation function."""
    logger.info("="*80)
    logger.info("Step5: Integrating Haploscan Results With Allele Info")
    logger.info("="*80)
    logger.info(f"Sample path: {args.samplepath}")
    logger.info(f"Gene name: {args.gene}")
    
    project_base = Path(args.samplepath) / args.gene
    
    if not project_base.exists():
        logger.error(f"Project base directory not found: {project_base}")
        sys.exit(1)
    
    seed_dirs = [d for d in project_base.iterdir() if d.is_dir()]
    seed_dirs = sorted(seed_dirs, key=extract_seed_number)
    logger.info(f"Found {len(seed_dirs)} seed(s) to process")
    
    for seed_path in seed_dirs:
        process_seed(seed_path, seed_path.name)
    
    logger.info("Step5 completed")