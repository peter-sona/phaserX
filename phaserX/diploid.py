#!/usr/bin/env python3

"""
HaploScan Diploid Haplotype Pair Selection and Phase Matrix Construction
"""

import os
import sys
import math
import argparse
import itertools
import logging
import glob
import re
from collections import defaultdict
from typing import Dict, List, Tuple, Optional, Any, Set

import pandas as pd
import numpy as np

logger = logging.getLogger(__name__)


def parse_haploscan(tsv_file: str) -> Dict[str, Dict]:
    """Parse haploscan-style TSV file."""
    haplos = defaultdict(lambda: {"vid": set(), "score": None, "coverage": None})
    
    with open(tsv_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                continue
            try:
                pid, vid, score, cov = fields[0], fields[1], fields[2], fields[3]
                score = float(score)
                cov = float(cov)
            except (ValueError, IndexError):
                continue
            haplos[pid]["vid"].add(vid)
            haplos[pid]["score"] = score
            haplos[pid]["coverage"] = cov
    
    return haplos


def annot_file(input_dir: str) -> pd.DataFrame:
    """Load annotation file from merged variants."""
    fdir = os.path.abspath(os.path.join(f"{input_dir}", ".."))
    sample_ID = os.path.basename(fdir)
    merge_files = glob.glob(os.path.join(fdir, f"{sample_ID}*Matrix.tsv"))
    
    if not merge_files:
        raise FileNotFoundError(f"No matrix file found in {fdir}")
    
    df = pd.read_csv(merge_files[0], sep='\t')
    return df


def conflict_penalty(h1: Dict, h2: Dict) -> int:
    """Calculate penalty for overlapping variants."""
    return len(h1["vid"] & h2["vid"])


def pair_score(h1: Dict, h2: Dict, penalty_weight: float) -> float:
    """Calculate total likelihood score for a diploid pair."""
    return h1["score"] + h2["score"] - (conflict_penalty(h1, h2) * penalty_weight)


def select_best_pair(haplos: Dict[str, Dict], penalty_weight: float) -> Tuple[Optional[Tuple[str, str]], float]:
    """Select the best diploid pair."""
    best_pair = None
    best_score = float(-math.inf)
    haplo_ids = list(haplos.keys())
    
    for pid1, pid2 in itertools.combinations(haplo_ids, 2):
        score = pair_score(haplos[pid1], haplos[pid2], penalty_weight)
        if score > best_score:
            best_score = score
            best_pair = (pid1, pid2)
    
    return best_pair, best_score


def build_phase_matrix(h1: Dict, h2: Dict) -> Tuple[List[str], List[List[str]]]:
    """Build phase matrix for the best haplotype pair."""
    variants = sorted(h1["vid"] | h2["vid"])
    matrix = []
    for h in (h1, h2):
        row = ["O" if v in h["vid"] else "X" for v in variants]
        matrix.append(row)
    return variants, matrix


def create_phaserx_input(tsv_files: List[str], annot_dict: Dict, outdir: str, 
        gene_name: str, sample_name: str) -> str:
    """Create phaserX input file."""
    phaserX_infile = os.path.join(outdir, f"{sample_name}.{gene_name}.PhaseX_AnnotFile.csv")
    head_cols = "Seed,SNV,HaploScore,HaploCoverage,Chr,Pos,REF,ALT,GENE,Funct,CALLER,GT,REF_DEPTH,ALT_DEPTH"
    
    with open(phaserX_infile, 'w') as out_f:
        out_f.write(f"{head_cols}\n")
        for hapfile in tsv_files:
            if not os.path.isfile(hapfile):
                continue
            with open(hapfile, 'r') as ff:
                for hapline in ff:
                    haplines = hapline.strip().split("\t")
                    if len(haplines) < 2:
                        continue
                    vid = haplines[1]
                    if vid in annot_dict:
                        row = annot_dict[vid]
                        out_f.write(f"{haplines[0]},{haplines[1]},{haplines[2]},{haplines[3]},"
                                   f"{row.get('chr', 'NA')},{row.get('pos', 'NA')},{row.get('ref', 'NA')},"
                                   f"{row.get('alt', 'NA')},{row.get('Gene.refGene', 'NA')},"
                                   f"{row.get('CALLER', 'NA')},{row.get('ExonicFunc.refGene', 'NA')},"
                                   f"{row.get('GT', 'NA')},{row.get('REF_DEPTH', 'NA')},{row.get('ALT_DEPTH', 'NA')}\n")
    
    return phaserX_infile


def write_haplotype_results(results: Dict, annot_dict: Dict, outdir: str, 
        gene_name: str, sample_name: str) -> None:
    """Write detailed haplotype results."""
    if results is None:
        return
    
    p1, p2 = results["best_pair"]
    best_score = results["best_score"]
    variants = results["variants"]
    matrix = results["matrix"]
    haplos = results["haplos"]
    
    output_file = os.path.join(outdir, f"{sample_name}.{gene_name}.phased.tsv")
    seed_name = p1.split(":")[0]
    
    with open(output_file, 'w') as fw:
        fw.write(f"\n#SEED{seed_name.split('seed')[-1]}  best_score={best_score:.4f}\n")
        fw.write(f"#PAIR_1 {p1}\n#PAIR_2 {p2}\n")
        fw.write(f"Vid\tPAIR1_CALL\tPAIR2_CALL\tGT_CORR\tGENE\tFunct\tCALLER\tGT_raw\tREF_DEPTH\tALT_DEPTH\n")
        
        for i, var in enumerate(variants):
            mat_ref = 1 if matrix[0][i] == "O" else 0
            mat_alt = 1 if matrix[1][i] == "O" else 0
            gt = f"{mat_ref}|{mat_alt}"
            
            if var in annot_dict:
                row = annot_dict[var]
                fw.write(f"{var}\t{mat_ref}\t{mat_alt}\t{gt}\t{row.get('Gene.refGene', 'NA')}\t"
                        f"{row.get('ExonicFunc.refGene', 'NA')}\t{row.get('CALLER', 'NA')}\t"
                        f"{row.get('GT', 'NA')}\t{row.get('REF_DEPTH', 'NA')}\t{row.get('ALT_DEPTH', 'NA')}\n")


def run_stage(tsv_file: str, outdir: str, penalty_weight: float) -> Dict[str, Any]:
    """Run the complete phasing pipeline."""
    haplos = parse_haploscan(tsv_file)
    best_pair, best_score = select_best_pair(haplos, penalty_weight)
    
    if best_pair is None:
        return None
    
    p1, p2 = best_pair
    variants, matrix = build_phase_matrix(haplos[p1], haplos[p2])
    
    return {
        "best_pair": best_pair,
        "best_score": best_score,
        "variants": variants,
        "matrix": matrix,
        "haplos": haplos,
    }


def run_diploid(args):
    """Main diploid function."""
    logger.info("="*80)
    logger.info("HaploScan Diploid Haplotype Pair Selection")
    logger.info("="*80)
    logger.info(f"Gene directory: {args.gene_dir}")
    logger.info(f"Penalty weight: {args.penalty_weight}")
    
    if not os.path.isdir(args.gene_dir):
        logger.error(f"Gene directory not found: {args.gene_dir}")
        sys.exit(1)
    
    os.makedirs(args.outdir, exist_ok=True)
    
    seed_dirs = os.listdir(args.gene_dir)
    hapfile_list = []
    
    for seed_dir in seed_dirs:
        seed_path = os.path.join(args.gene_dir, seed_dir)
        if not os.path.isdir(seed_path):
            continue
        hapfile = glob.glob(os.path.join(seed_path, "*_haploscan_result.tsv"))
        if hapfile:
            hapfile_list.append(hapfile[0])
    
    if not hapfile_list:
        logger.error("No *_haploscan_result.tsv files found")
        sys.exit(1)
    
    try:
        annot_df = annot_file(args.gene_dir)
    except Exception as e:
        logger.error(f"Failed to load annotation file: {e}")
        sys.exit(1)
    
    annot_dict = {row["Vid"]: row for _, row in annot_df.iterrows()}
    
    sample_dir = os.path.abspath(os.path.join(args.gene_dir, ".."))
    sample_name = os.path.basename(sample_dir)
    gene_name = os.path.basename(args.gene_dir.rstrip('/'))
    
    for tsvfile in hapfile_list:
        results = run_stage(tsvfile, args.outdir, args.penalty_weight)
        if results:
            write_haplotype_results(results, annot_dict, args.outdir, gene_name, sample_name)
    
    logger.info("Processing completed")