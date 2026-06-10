#!/usr/bin/env python3
"""
Step 1: Generating Variant Matrix
"""

import argparse
import os
import sys
import time
import logging
import pandas as pd
import re
from pathlib import Path

logger = logging.getLogger(__name__)


def expand_multiallelic_gt(row, caller_col):
    """Universal multi-ALT GT expander"""
    gt_raw = row.get(caller_col)

    if pd.isna(gt_raw) or gt_raw in {"NA", ".", ""} or "," not in str(gt_raw):
        return None
    gt_parts = str(gt_raw).split(":")
    if len(gt_parts) < 2:
        return None

    gt_original = gt_parts[0]
    depths = gt_parts[1].split(",")
    ref_depth = depths[0]
    alt_only = depths[1:]

    alt_alleles = str(row["alt.nucl"]).split(",")
    func = str(row["Func.refGene"]).split(",")
    efunc = str(row["ExonicFunc.refGene"]).split(",")
    if len(alt_only) != len(alt_alleles):
        return None

    records = []
    final_gt = "0/1" if len(alt_alleles) > 1 else gt_original

    for alt, alt_depth, f, ef in zip(alt_alleles, alt_only, func, efunc):
        new_row = {
            "Chr": row["Chr"],
            "Post": row["Post"],
            "ref.nucl": row["ref.nucl"],
            "alt.nucl": alt,
            "Gene.refGene": row["Gene.refGene"],
            "Func.refGene": f,
            "ExonicFunc.refGene": ef,
            "Num. of call": row["Num. of call"],
            caller_col: f"{final_gt}:{ref_depth},{alt_depth}",
        }
        records.append(new_row)

    return pd.DataFrame(records)


def expand_all_callers(df):
    """Expand multi-allelic calls for all callers"""
    caller_cols = ["GT adiscan", "GT mutect2", "GT strelka", "GT varscan"]

    for caller in caller_cols:
        mask_multi = df[caller].astype(str).str.contains(",", na=False)
        multi_rows = df[mask_multi]
        single_rows = df[~mask_multi]

        expanded_frames = []
        repeat_idx = []

        for idx, row in multi_rows.iterrows():
            expanded = expand_multiallelic_gt(row, caller)
            if expanded is not None:
                expanded_frames.append(expanded)
                repeat_idx.extend([idx] * len(expanded))

        if expanded_frames:
            expanded_df = pd.concat(expanded_frames, ignore_index=True)

            for other in set(caller_cols) - {caller}:
                expanded_df[other] = df.loc[repeat_idx, other].values

            df = pd.concat([single_rows, expanded_df], ignore_index=True)
        else:
            df = single_rows.copy()

    return df


def extract_variants_by_caller(df, gt_column, caller_label):
    """Extract variants for a specific caller"""
    sub = df[df[gt_column] != "."].copy()
    sub["CALLER"] = caller_label
    sub["Vid"] = (
        sub["Chr"].astype(str) + ":" +
        sub["Post"].astype(str) + ":" +
        sub["ref.nucl"].astype(str) + ":" +
        sub["alt.nucl"].astype(str)
    )

    return sub[[
        "Chr", "Post", "ref.nucl", "alt.nucl",
        "Gene.refGene", "ExonicFunc.refGene",
        "CALLER", "Vid"
    ]]


def parse_gt_depths(df, gt_column, variant_data):
    """Parse genotype depths from GT column"""
    gt_info = variant_data[["Vid", gt_column]].copy()
    gt_info = gt_info[gt_info[gt_column] != "."]

    parsed = gt_info[gt_column].str.split(r"[:|,]", expand=True)
    parsed.columns = ["GT", "REF_DEPTH", "ALT_DEPTH"]
    parsed["Vid"] = gt_info["Vid"].values

    return df.merge(parsed, on="Vid", how="inner")


def run_preprocessing(args):
    """Main preprocessing function"""
    logger.info("Step 1: Generating Variant Matrix")
    
    data_file = args.vcf_var
    tumor_sample = args.sampleID
    out_path = os.path.join(args.output_dir, tumor_sample)
    os.makedirs(out_path, exist_ok=True)

    start_time = time.time()

    # Read input
    variant_data = pd.read_csv(data_file, sep="\t", dtype=str)

    chromosome_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    target_region = "exonic"

    # Filtering
    variant_data = variant_data[
        variant_data["Func.refGene"].str.contains(target_region, na=False) &
        variant_data["Chr"].isin(chromosome_order) &
        ~variant_data["Func.refGene"].str.contains("ncRNA|splicing", na=False) &
        ~variant_data["ExonicFunc.refGene"].str.contains("unknown", na=False)
    ].copy()

    # Expand multi-allelic calls
    variant_data = expand_all_callers(variant_data)

    # Normalize annotations
    variant_data.loc[
        variant_data["Func.refGene"].str.contains("exonic", na=False),
        "Func.refGene"
    ] = "exonic"

    variant_data["ExonicFunc.refGene"] = (
        variant_data["ExonicFunc.refGene"]
        .str.split(";").str[0]
        .str.replace(r"^([a-zA-Z_]+).*", r"\1", regex=True)
    )

    # Create Vid
    variant_data["Vid"] = (
        variant_data["Chr"] + ":" +
        variant_data["Post"] + ":" +
        variant_data["ref.nucl"] + ":" +
        variant_data["alt.nucl"]
    )

    # Extract caller-specific variants
    caller_variants = pd.concat([
        extract_variants_by_caller(variant_data, "GT adiscan", "Adiscan"),
        extract_variants_by_caller(variant_data, "GT mutect2", "Mutect2"),
        extract_variants_by_caller(variant_data, "GT strelka", "Strelka"),
        extract_variants_by_caller(variant_data, "GT varscan", "Varscan"),
    ], ignore_index=True)

    caller_variants["Post"] = caller_variants["Post"].astype(int)

    gt_mapping = {
        "Adiscan": "GT adiscan",
        "Mutect2": "GT mutect2",
        "Strelka": "GT strelka",
        "Varscan": "GT varscan",
    }

    parsed_variants = pd.concat([
        parse_gt_depths(
            caller_variants[caller_variants["CALLER"] == caller],
            gt_col,
            variant_data
        )
        for caller, gt_col in gt_mapping.items()
    ], ignore_index=True)

    # Sorting
    parsed_variants["Chr"] = pd.Categorical(
        parsed_variants["Chr"],
        categories=chromosome_order,
        ordered=True
    )

    parsed_variants = parsed_variants.sort_values(["Chr", "Post"])

    # Final formatting
    parsed_variants = parsed_variants.rename(columns={
        "Chr": "chr",
        "Post": "pos",
        "ref.nucl": "ref",
        "alt.nucl": "alt"
    })

    # Column order
    columns_order = [
        "Vid", "chr", "pos", "ref", "alt",
        "Gene.refGene", "ExonicFunc.refGene",
        "CALLER", "GT", "REF_DEPTH", "ALT_DEPTH"
    ]

    unique_variants = parsed_variants.drop_duplicates("Vid").copy()
    unique_variants["GT"] = unique_variants["GT"].astype(str)
    unique_variants = unique_variants[columns_order]

    # Output
    output_file = os.path.join(out_path, f"{tumor_sample}_Matrix.tsv")
    unique_variants.to_csv(output_file, sep="\t", index=False)

    logger.info(f"Processed {len(unique_variants)} unique variants")
    logger.info(f"Output: {output_file}")

    end_time = time.time()
    logger.info(f"Step 1 completed in {end_time - start_time:.2f} seconds")

    return output_file