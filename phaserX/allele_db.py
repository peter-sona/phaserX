#!/usr/bin/env python3

"""
Step3: Seed Allele Sequence DB Generation from Reference Genome
"""

import argparse
import os
import time
import itertools
import multiprocessing as mp
import logging
from collections import OrderedDict
from typing import Dict, List, Tuple, Optional, Any
import pandas as pd
from Bio import SeqIO

logger = logging.getLogger(__name__)


def extract_pos(vid: str) -> int:
    """Extract position from vid string."""
    try:
        return int(vid.split(":")[1])
    except (IndexError, ValueError):
        return 0


def build_overlap_matrix(df: pd.DataFrame) -> Dict:
    """Build overlap matrix for variants."""
    overlap = {}
    rows = {r["vid"]: r for _, r in df.iterrows()}
    vids = list(rows.keys())

    for v1 in vids:
        for v2 in vids:
            if v1 == v2:
                overlap[(v1, v2)] = True
                continue
            
            r1 = rows[v1]
            r2 = rows[v2]
            start1 = r1["rel_pos"]
            end1 = start1 + len(r1["ref"]) - 1
            start2 = r2["rel_pos"]
            end2 = start2 + len(r2["ref"]) - 1
            
            physical_overlap = not (end1 < start2 or end2 < start1)
            overlap[(v1, v2)] = physical_overlap
    
    return overlap


def valid_combinations_by_size(args: Tuple[List[str], int, Dict]) -> List[List[str]]:
    """Generate non-overlapping combinations."""
    vids, size, overlap = args
    valid = []
    
    for combo in itertools.combinations(vids, size):
        ok = True
        for a, b in itertools.combinations(combo, 2):
            if overlap.get((a, b), False) or overlap.get((b, a), False):
                ok = False
                break
        if ok:
            valid.append(list(combo))
        
    return valid


def apply_variant_to_sequence(seq_list: List[str], pos_in_seq: int, ref: str, alt: str) -> List[str]:
    """Apply a single variant to a sequence."""
    idx = pos_in_seq
    
    if len(ref) == len(alt) == 1:
        seq_list[idx] = alt
    elif len(ref) == len(alt) and len(ref) > 1:
        seq_list[idx:idx+len(ref)] = list(alt)
    elif len(ref) < len(alt):
        insert = list(alt[len(ref):])
        seq_list = seq_list[:idx+1] + insert + seq_list[idx+1:]
    elif len(ref) > len(alt):
        del seq_list[idx:idx+len(ref)]
        if alt:
            seq_list[idx:idx] = list(alt)
    
    return seq_list


def extract_reference_sequence(chromosome: str, start: int, end: int, 
                               reference_dict: Dict) -> str:
    """Extract sequence from reference genome."""
    chrom_key = chromosome
    if chrom_key not in reference_dict:
        if not chrom_key.startswith('chr'):
            chrom_key = f"chr{chromosome}"
        else:
            chrom_key = chromosome.replace('chr', '')
    
    if chrom_key not in reference_dict:
        raise KeyError(f"Chromosome {chromosome} not found in reference genome")
    
    seq = reference_dict[chrom_key].seq[start-1:end]
    return str(seq).upper()


def get_region_from_variants(variants_df: pd.DataFrame, padding_size: int) -> Tuple[Optional[int], Optional[int], Optional[int]]:
    """Get genomic region from list of variants with padding."""
    if variants_df.empty:
        return None, None, None
    
    min_pos = variants_df["pos"].min()
    max_pos = variants_df["pos"].max()
    
    start = max(1, min_pos - padding_size)
    end = max_pos + padding_size
    
    return start, end, end - start + 1


def load_reference_genome(reference_file: str) -> Dict:
    """Load reference genome into memory."""
    logger.info(f"Loading reference genome from {reference_file}...")
    reference_dict = {}
    for record in SeqIO.parse(reference_file, "fasta"):
        reference_dict[record.id] = record
    logger.info(f"Loaded {len(reference_dict)} chromosomes/contigs")
    return reference_dict


def process_seed(seed_id: str, var_all: pd.DataFrame, reference_dict: Dict, 
                target_gene: str, output_base: str, padding: int, 
                threads: int) -> Dict:
    """Process a single seed."""
    logger.info(f"Processing {seed_id}")
    seed_data = var_all[var_all["Seed_ID"] == seed_id].copy()
    chr_name = seed_data["chr"].iloc[0]
    
    region_start, region_end, region_length = get_region_from_variants(seed_data, padding)
    
    if region_start is None:
        logger.warning(f"No variants found for seed {seed_id}")
        return {"seed_id": seed_id, "status": "no_variants", "alleles": 0}
    
    try:
        reference_sequence = extract_reference_sequence(chr_name, region_start, region_end, reference_dict)
    except KeyError as e:
        logger.error(f"Error: {e}")
        return {"seed_id": seed_id, "status": "chromosome_error", "alleles": 0}
    
    seed_path = os.path.join(output_base, target_gene, seed_id)
    os.makedirs(seed_path, exist_ok=True)
    
    seed_data["vid"] = seed_data["chr"] + ":" + seed_data["pos"].astype(str) + ":" + seed_data["ref"] + ":" + seed_data["alt"]
    seed_data["rel_pos"] = seed_data["pos"] - region_start + 1
    
    vids = seed_data["vid"].tolist()
    n_variants = len(vids)
    
    if n_variants == 0:
        return {"seed_id": seed_id, "status": "no_variants", "alleles": 0}
    
    overlap_matrix = build_overlap_matrix(seed_data)
    
    with mp.Pool(threads) as pool:
        tasks = [(vids, i, overlap_matrix) for i in range(1, n_variants + 1)]
        combi_nested = pool.map(valid_combinations_by_size, tasks)
    
    combi_list = [c for sub in combi_nested for c in sub]
    
    final_combi = {",".join(c): c for c in combi_list}
    
    ref_seq_list = list(reference_sequence)
    allele_result = {}
    
    for comb_name, var_list in final_combi.items():
        seq_list = ref_seq_list.copy()
        vars_to_apply = seed_data[seed_data["vid"].isin(var_list)].sort_values("rel_pos")
        
        position_shift = 0
        
        for _, v in vars_to_apply.iterrows():
            adjusted_pos = v["rel_pos"] + position_shift - 1
            
            if adjusted_pos < 0:
                adjusted_pos = 0
            elif adjusted_pos > len(seq_list):
                adjusted_pos = len(seq_list)
            
            new_seq_list = apply_variant_to_sequence(seq_list, int(adjusted_pos), v["ref"], v["alt"])
            position_shift += len(new_seq_list) - len(seq_list)
            seq_list = new_seq_list
        
        allele_result[comb_name] = "".join(seq_list)
    
    if not allele_result:
        return {"seed_id": seed_id, "status": "no_alleles", "alleles": 0}
    
    allele_rows = []
    for comb_name, sequence in allele_result.items():
        allele_rows.append({"combi": comb_name, "seq": sequence, "length": len(sequence)})
    
    allele_df = pd.DataFrame(allele_rows)
    allele_df["seq_str"] = allele_df["seq"].astype(str)
    dup_mask = allele_df.duplicated(subset=["seq_str"], keep="first")
    allele_df_unique = allele_df[~dup_mask].copy().drop(columns=["seq_str"])
    
    ref_row = pd.DataFrame([{"combi": "human_ref", "seq": reference_sequence, "length": len(reference_sequence)}])
    allele_df_unique["index"] = "allele"
    ref_row["index"] = "ref"
    
    all_alleles = pd.concat([ref_row, allele_df_unique], ignore_index=True)
    all_alleles["exon"] = "1"
    
    allele_names = []
    for i, row in all_alleles.iterrows():
        if row["index"] == "ref":
            allele_name = f"{target_gene}*{seed_id}:human_ref"
        else:
            allele_name = f"{target_gene}*{seed_id}:{i:03d}"
        allele_names.append(allele_name)
    
    all_alleles["allele"] = allele_names
    all_alleles[["allele", "exon", "seq"]].to_csv(
        os.path.join(seed_path, f"{seed_id}_allele_table.tsv"), sep="\t", index=False
    )
    
    with open(os.path.join(seed_path, f"{seed_id}.db"), "w") as f:
        for _, row in all_alleles.iterrows():
            f.write(f"#{row['allele']}\n")
            f.write(f">EX1\n")
            seq = row["seq"]
            for i in range(0, len(seq), 60):
                f.write(seq[i:i+60] + "\n")
        f.write("#\n")
    
    region_info = pd.DataFrame([[
        target_gene, chr_name, region_start, region_end, padding,
        n_variants, region_length, len(combi_list), len(allele_df_unique)
    ]], columns=["Gene", "Contig", "Start", "End", "Padding", 
                 "NumVariants", "RegionLength", "TotalCombinations", "UniqueAlleles"])
    region_info.to_csv(os.path.join(seed_path, f"{seed_id}_range.tsv"), sep="\t", index=False)
    
    variant_info = seed_data[["vid", "chr", "pos", "ref", "alt", "rel_pos"]].copy()
    variant_info.to_csv(os.path.join(seed_path, f"{seed_id}_variants.tsv"), sep="\t", index=False)
    
    return {"seed_id": seed_id, "status": "success", "alleles": len(allele_df_unique), "variants": n_variants}


def run_allele_db(args):
    """Main allele DB generation function."""
    logger.info("="*80)
    logger.info("Step3: Seed Allele DB Generation from Reference Genome")
    logger.info("="*80)
    logger.info(f"Input file: {args.seedfile}")
    logger.info(f"Reference genome: {args.ref}")
    logger.info(f"Target gene: {args.gene}")
    logger.info(f"Threads: {args.threads}")
    logger.info(f"Padding: {args.padding} bp")
    
    if not os.path.exists(args.seedfile):
        raise FileNotFoundError(f"Input file not found: {args.seedfile}")
    if not os.path.exists(args.ref):
        raise FileNotFoundError(f"Reference genome not found: {args.ref}")
    
    var_all = pd.read_csv(args.seedfile, sep="\t")
    var_all = var_all[var_all["Gene"] == args.gene]
    
    if var_all.empty:
        logger.warning(f"No data found for gene {args.gene}")
        return
    
    reference_dict = load_reference_genome(args.ref)
    seed_ids = var_all["Seed_ID"].unique()
    logger.info(f"Found {len(seed_ids)} seed(s) to process")
    
    output_base = os.path.dirname(args.seedfile)
    
    for seed_id in seed_ids:
        process_seed(seed_id, var_all, reference_dict, args.gene, output_base, args.padding, args.threads)
    
    logger.info("Done")