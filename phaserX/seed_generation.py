#!/usr/bin/env python3

"""
Haplotype-aware variant grouping with visualization.
"""

import argparse
import sys
import logging
import os
from collections import defaultdict
from itertools import combinations
from typing import Dict, List, Set, Tuple, Optional, Any

import pysam
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import networkx as nx
from matplotlib.lines import Line2D

logger = logging.getLogger(__name__)

REQUIRED_CONNECTION_COLS = [
    'variant1', 'variant2', 'vaf1', 'vaf2', 'pct_change1', 'pct_change2',
    'total_depth1', 'total_depth2', 'phase_ratio', 'connected',
    'cooccur_reads', 'total_alt1', 'total_alt2'
]

DEFAULT_CONFIG = {
    'min_mapq': 20,
    'min_base_q': 20,
    'min_alt_depth': 5,
    'min_cooccur': 3,
    'min_phase_ratio': 0.2,
    'region_padding': 150,
    'max_variant_distance': 500,
    'min_total_depth_for_ratio': 5,
}


def load_variants(variant_file: str, gene_name: Optional[str] = None, 
                  config: Optional[Dict] = None) -> pd.DataFrame:
    """Load variants, filter by ALT_DEPTH and optionally by gene"""
    if config is None:
        config = DEFAULT_CONFIG
    
    logger.info(f"Loading variants from {variant_file}")
    df = pd.read_csv(variant_file, sep='\t')
    logger.debug(f"Loaded {len(df)} total variants")
    
    if gene_name:
        if 'Gene.refGene' not in df.columns:
            logger.warning(f"'Gene.refGene' column not found. Cannot filter by gene '{gene_name}'")
        else:
            original_len = len(df)
            df = df[df['Gene.refGene'] == gene_name].copy()
            logger.info(f"Filtered by gene '{gene_name}': kept {len(df)} out of {original_len} variants")
    
    df_filtered = df.copy()
    logger.info(f"Loaded {len(df)} variants, kept {len(df_filtered)} candidates")
    df_filtered = df_filtered.sort_values('pos')
    
    return df_filtered


def get_read_haplotypes(bam_file: str, variants_df: pd.DataFrame, 
                        gene: Optional[str], config: Dict) -> Tuple[Dict, Dict, List, List, List, Dict, Dict]:
    """Extract haplotype pattern for each read covering multiple variants."""
    chrom = variants_df.iloc[0]['chr']
    positions = variants_df['pos'].tolist()
    refs = variants_df['ref'].tolist()
    alts = variants_df['alt'].tolist()
    variant_ids = variants_df['Vid'].tolist()
    funcs = variants_df['ExonicFunc.refGene'].tolist()
    
    logger.info(f"Analyzing {len(positions)} variants on {chrom}")
    
    read_patterns = defaultdict(dict)
    variant_reads = defaultdict(set)
    variant_ref_counts = defaultdict(int)
    variant_total_depths = defaultdict(int)
    
    bam = pysam.AlignmentFile(bam_file, 'rb')
    
    min_pos = min(positions)
    max_pos = max(positions)
    start = max(0, min_pos - config['region_padding'])
    end = max_pos + config['region_padding']
    
    logger.info(f"Fetching reads from region {chrom}:{start}-{end}")
    
    read_count = 0
    reads_with_variants = 0
    
    for read in bam.fetch(chrom, start, end):
        if read.is_unmapped or read.is_secondary or read.is_supplementary:
            continue
        if read.mapping_quality < config['min_mapq']:
            continue
        
        read_count += 1
        if read_count % 10000 == 0:
            logger.debug(f"Processed {read_count} reads...")
        
        read_positions = read.get_reference_positions(full_length=False)
        
        for idx, (pos, ref, alt, vid) in enumerate(zip(positions, refs, alts, variant_ids)):
            if pos-1 not in read_positions:
                continue
            
            base_idx = read_positions.index(pos-1)
            if base_idx >= len(read.query_sequence):
                continue
            
            base = read.query_sequence[base_idx]
            
            if read.query_qualities and read.query_qualities[base_idx] < config['min_base_q']:
                continue
            
            if base == alt:
                read_patterns[read.query_name][idx] = 'alt'
                variant_reads[vid].add(read.query_name)
                variant_total_depths[vid] += 1
                reads_with_variants += 1
            elif base == ref:
                read_patterns[read.query_name][idx] = 'ref'
                variant_ref_counts[vid] += 1
                variant_total_depths[vid] += 1
    
    bam.close()
    logger.info(f"Total reads processed: {read_count}")
    logger.info(f"Reads covering at least one variant: {reads_with_variants}")
    
    return read_patterns, variant_reads, positions, variant_ids, funcs, variant_ref_counts, variant_total_depths


def build_cooccurrence(read_patterns: Dict, variant_ids: List, 
                       positions: List, config: Dict,
                       variant_ref_counts: Dict, variant_total_depths: Dict,
                       variants_df: pd.DataFrame) -> pd.DataFrame:
    """Build co-occurrence matrix."""
    n_variants = len(variant_ids)
    cooccur = defaultdict(lambda: defaultdict(int))
    total_alt = defaultdict(int)
    
    for read_name, pattern in read_patterns.items():
        alt_indices = [idx for idx, call in pattern.items() if call == 'alt']
        for idx in alt_indices:
            total_alt[idx] += 1
        for i, j in combinations(alt_indices, 2):
            if i < j:
                cooccur[i][j] += 1
            else:
                cooccur[j][i] += 1
    
    results = []
    
    for i in range(n_variants):
        for j in range(i+1, n_variants):
            both_alt = cooccur[i][j]
            max_possible = min(total_alt[i], total_alt[j])
            phase_ratio = both_alt / max_possible if max_possible > 0 else 0.0
            connected = phase_ratio >= config['min_phase_ratio']
            
            vid1 = variant_ids[i]
            vid2 = variant_ids[j]
            
            total_depth1 = variant_total_depths.get(vid1, 0)
            total_depth2 = variant_total_depths.get(vid2, 0)
            alt1 = total_alt[i]
            alt2 = total_alt[j]
            ref1 = variant_ref_counts.get(vid1, 0)
            ref2 = variant_ref_counts.get(vid2, 0)
            
            vaf1 = alt1 / total_depth1 if total_depth1 > 0 else 0.0
            vaf2 = alt2 / total_depth2 if total_depth2 > 0 else 0.0
            
            if alt1 > 0:
                pct_change1 = ((ref1 - alt1) / alt1) * 100
            else:
                pct_change1 = float('inf') if ref1 > 0 else 0.0
            
            if alt2 > 0:
                pct_change2 = ((ref2 - alt2) / alt2) * 100
            else:
                pct_change2 = float('inf') if ref2 > 0 else 0.0
            
            results.append({
                'variant1': vid1,
                'variant2': vid2,
                'distance': abs(positions[j] - positions[i]),
                'cooccur_reads': both_alt,
                'phase_ratio': round(phase_ratio, 3),
                'connected': connected,
                'vaf1': round(vaf1, 4),
                'vaf2': round(vaf2, 4),
                'pct_change1': round(pct_change1, 2) if pct_change1 != float('inf') else 'inf',
                'pct_change2': round(pct_change2, 2) if pct_change2 != float('inf') else 'inf',
                'total_depth1': total_depth1,
                'total_depth2': total_depth2,
                'total_alt1': alt1,
                'total_alt2': alt2
            })
    
    return pd.DataFrame(results)


def group_connected_variants(cooccur_df: pd.DataFrame, variant_ids: List, 
                             positions: List) -> List[List[str]]:
    """Group variants that are connected using BFS."""
    if cooccur_df.empty:
        return []
    
    adj = defaultdict(set)
    connected_df = cooccur_df[cooccur_df['connected']]
    
    for _, row in connected_df.iterrows():
        adj[row['variant1']].add(row['variant2'])
        adj[row['variant2']].add(row['variant1'])
    
    visited = set()
    groups = []
    
    for variant in variant_ids:
        if variant in visited:
            continue
        
        queue = [variant]
        group = set()
        
        while queue:
            v = queue.pop(0)
            if v in visited:
                continue
            visited.add(v)
            group.add(v)
            for neighbor in adj[v]:
                if neighbor not in visited:
                    queue.append(neighbor)
        
        if len(group) > 1:
            groups.append(list(group))
    
    return groups


def generate_seed_output(haplotypes: Dict, gene_name: str, variant_df: pd.DataFrame, 
                        outfile: str) -> None:
    """Generate seed output file."""
    variant_info = {}
    for idx, row in variant_df.iterrows():
        vid = row["Vid"]
        variant_info[vid] = {
            'chr': row["chr"],
            'pos': row["pos"],
            'ref': row["ref"],
            'alt': row["alt"]
        }
    
    with open(outfile, "w") as out:
        out.write("Gene\tExon\tSeed_ID\tchr\tpos\tref\talt\trange\tVid\n")
        
        for hap_id, hap_info in haplotypes.items():
            variants = hap_info.get('variants', [])
            if not variants:
                continue
            
            variants_sorted = sorted(variants, key=lambda v: variant_info.get(v, {}).get('pos', 0))
            haplotype_range = hap_info.get('range', 'N/A-N/A')
            
            for variant in variants_sorted:
                if variant in variant_info:
                    info = variant_info[variant]
                    out.write(f"{gene_name}\t1\t{hap_id}\t{info['chr']}\t{info['pos']}\t"
                             f"{info['ref']}\t{info['alt']}\t{haplotype_range}\t{variant}\n")


def output_results(variants_df: pd.DataFrame, cooccur_df: pd.DataFrame, 
                  groups: List[List[str]], read_patterns: Dict, positions: List, 
                  variant_ids: List, output_prefix: str, gene_name: Optional[str] = None, 
                  config: Optional[Dict] = None) -> None:
    """Generate all output files."""
    if config is None:
        config = DEFAULT_CONFIG
    
    all_connected = set()
    for group in groups:
        all_connected.update(group)
    unconnected = variants_df[~variants_df['Vid'].isin(all_connected)]['Vid'].tolist()
    
    os.makedirs(os.path.dirname(output_prefix) if os.path.dirname(output_prefix) else '.', exist_ok=True)
    
    haplotypes = {}
    
    with open(f"{output_prefix}_haplotype_groups.txt", 'w') as f:
        if gene_name:
            f.write(f"SEED GROUPS FOR {gene_name}\n")
        else:
            f.write("SEED GROUPS\n")
        f.write("="*80 + "\n\n")
        
        for i, group in enumerate(groups, 1):
            f.write(f"Seed {i} ({len(group)} variants):\n")
            hap_id = f"{gene_name}_EX1_seed{i}" if gene_name else f"SEED{i}"
            
            group_vars = variants_df[variants_df['Vid'].isin(group)].sort_values('pos')
            vars_list = sorted(group_vars["Vid"].tolist(), key=lambda x: int(x.split(':')[1]))
            
            haplotypes[hap_id] = {
                'variants': vars_list,
                'range': f"{group_vars['pos'].min()}-{group_vars['pos'].max()}"
            }
            
            for _, var in group_vars.iterrows():
                func = var.get('ExonicFunc.refGene', 'N/A')
                f.write(f"  {var['Vid']} (pos {var['pos']}, {func})\n")
        
        if unconnected:
            f.write(f"\nUnconnected variants:\n")
            for var in unconnected:
                var_info = variants_df[variants_df["Vid"] == var].iloc[0]
                func = var_info.get('ExonicFunc.refGene', 'N/A')
                f.write(f"  {var}\tpos={var_info['pos']}\t{func}\n")
    
    if gene_name:
        generate_seed_output(haplotypes, gene_name, variants_df, f"{output_prefix}_seeds.tsv")
    
    cooccur_df.to_csv(f"{output_prefix}_connection_table.tsv", sep='\t', index=False)
    logger.info(f"Output files saved with prefix: {output_prefix}")


def run_seed_generation(args):
    """Main seed generation function."""
    logger.info("="*80)
    logger.info("Haplotype-Aware Variant Grouping")
    logger.info("="*80)
    
    config = {
        'min_mapq': args.min_mapq,
        'min_base_q': args.min_base_q,
        'min_alt_depth': args.min_alt_depth,
        'min_cooccur': args.min_cooccur,
        'min_phase_ratio': args.min_phase_ratio,
        'region_padding': args.region_padding,
        'max_variant_distance': args.max_variant_distance,
        'min_total_depth_for_ratio': args.min_total_depth_for_ratio,
    }
    
    variants_df = load_variants(args.variant_file, args.gene, config)
    
    if len(variants_df) < 2:
        logger.error("Need at least 2 variants for haplotype analysis")
        sys.exit(1)
    
    read_patterns, variant_reads, positions, variant_ids, funcs, variant_ref_counts, variant_total_depths = get_read_haplotypes(
        args.bam_file, variants_df, args.gene, config
    )
    
    if len(read_patterns) < 2:
        logger.error("Insufficient reads covering multiple variants")
        sys.exit(1)
    
    occurrence_matrix = build_cooccurrence(read_patterns, variant_ids, positions, config,
                                           variant_ref_counts, variant_total_depths, variants_df)
    
    cooccur_df = occurrence_matrix[occurrence_matrix["cooccur_reads"] >= config["min_cooccur"]]
    
    if cooccur_df.empty:
        logger.warning("No variant pairs found with sufficient co-occurrence")
        groups = []
    else:
        groups = group_connected_variants(cooccur_df, variant_ids, positions)
        logger.info(f"Identified {len(groups)} haplotype groups")
    
    if args.no_plots:
        all_connected = set()
        for group in groups:
            all_connected.update(group)
        unconnected = variants_df[~variants_df['Vid'].isin(all_connected)]['Vid'].tolist()
        
        with open(f"{args.output}_haplotype_groups.txt", 'w') as f:
            if args.gene:
                f.write(f"HAPLOTYPE GROUPS FOR {args.gene}\n")
            else:
                f.write("HAPLOTYPE GROUPS\n")
            f.write("="*80 + "\n\n")
            for i, group in enumerate(groups, 1):
                f.write(f"Haplotype {i}: {', '.join(group)}\n")
            if unconnected:
                f.write(f"\nUnconnected variants: {', '.join(unconnected)}\n")
    else:
        output_results(variants_df, cooccur_df, groups, read_patterns, positions, variant_ids,
                      args.output, args.gene, config)
    
    logger.info(f"Total variants analyzed: {len(variants_df)}")
    logger.info(f"Haplotype groups found: {len(groups)}")
