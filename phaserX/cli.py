#!/usr/bin/env python3
"""
PhaserX CLI - Main entry point for the haplotype phasing pipeline
"""

import argparse
import sys
import os
import logging
from pathlib import Path
from datetime import datetime

from phaserX.preprocessing import run_preprocessing
from phaserX.seed_generation import run_seed_generation
from phaserX.allele_db import run_allele_db
from phaserX.scoring import run_scoring
from phaserX.annotation import run_annotation
from phaserX.diploid import run_diploid

# Version
__version__ = "1.0.0"


def setup_logging(verbose: bool = False):
    """Configure logging for the CLI"""
    log_level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=log_level,
        format='%(asctime)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S'
    )
    return logging.getLogger(__name__)


def run_full_pipeline(args):
    """Run the complete pipeline from start to finish"""
    logger = setup_logging(args.verbose)
    
    start_time = datetime.now()
    logger.info("="*80)
    logger.info(f"PhaserX Pipeline v{__version__}")
    logger.info("Starting complete haplotype phasing pipeline")
    logger.info("="*80)
    logger.info(f"Start time: {start_time.strftime('%Y-%m-%d %H:%M:%S')}")
    logger.info(f"Sample: {args.sample_id}")
    logger.info(f"Gene: {args.gene}")
    logger.info(f"Output directory: {args.output_dir}")
    
    # Create output directory structure
    sample_output = os.path.join(args.output_dir, args.sample_id)
    os.makedirs(sample_output, exist_ok=True)
    
    # Step 1: Preprocessing - Generate variant matrix
    logger.info("\n" + "-"*40)
    logger.info("STEP 1/6: Generating Variant Matrix")
    logger.info("-"*40)
    
    preprocessing_args = argparse.Namespace(
        sampleID=args.sample_id,
        vcf_var=args.vcf_var,
        output_dir=args.output_dir,
        verbose=args.verbose
    )
    
    try:
        matrix_file = run_preprocessing(preprocessing_args)
        logger.info(f"✓ Step 1 completed: {matrix_file}")
    except Exception as e:
        logger.error(f"✗ Step 1 failed: {e}")
        sys.exit(1)
    
    # Step 2: Seed Generation - Haplotype-aware variant grouping
    logger.info("\n" + "-"*40)
    logger.info("STEP 2/6: Haplotype-Aware Variant Grouping")
    logger.info("-"*40)
    
    # Generate output prefix for seed generation
    seed_output_prefix = os.path.join(sample_output, f"{args.sample_id}_{args.gene}")
    
    seed_args = argparse.Namespace(
        variant_file=matrix_file,
        bam_file=args.bam_file,
        output=seed_output_prefix,
        gene=args.gene,
        min_mapq=getattr(args, 'min_mapq', 20),
        min_base_q=getattr(args, 'min_base_q', 20),
        min_alt_depth=getattr(args, 'min_alt_depth', 5),
        min_cooccur=getattr(args, 'min_cooccur', 3),
        min_phase_ratio=getattr(args, 'min_phase_ratio', 0.2),
        region_padding=getattr(args, 'region_padding', 150),
        max_variant_distance=getattr(args, 'max_variant_distance', 500),
        min_total_depth_for_ratio=getattr(args, 'min_total_depth_for_ratio', 5),
        no_plots=args.no_plots,
        verbose=args.verbose
    )
    
    try:
        run_seed_generation(seed_args)
        logger.info(f"✓ Step 2 completed")
    except Exception as e:
        logger.error(f"✗ Step 2 failed: {e}")
        sys.exit(1)
    
    # Step 3: Allele Database Generation
    logger.info("\n" + "-"*40)
    logger.info("STEP 3/6: Allele Database Generation")
    logger.info("-"*40)
    
    # Find the seeds.tsv file
    seeds_file = f"{seed_output_prefix}_seeds.tsv"
    if not os.path.exists(seeds_file):
        logger.error(f"Seeds file not found: {seeds_file}")
        sys.exit(1)
    
    allele_args = argparse.Namespace(
        seedfile=seeds_file,
        ref=args.reference_genome,
        gene=args.gene,
        threads=getattr(args, 'allele_threads', args.threads),
        padding=getattr(args, 'padding', 200),
        verbose=args.verbose
    )
    
    try:
        run_allele_db(allele_args)
        logger.info(f"✓ Step 3 completed")
    except Exception as e:
        logger.error(f"✗ Step 3 failed: {e}")
        sys.exit(1)
    
    # Step 4: Scoring - HAPLOscan execution
    logger.info("\n" + "-"*40)
    logger.info("STEP 4/6: HAPLOscan Execution (Allele Scoring)")
    logger.info("-"*40)
    
    scoring_args = argparse.Namespace(
        samplepath=args.output_dir,
        gene=args.gene,
        bamfile=args.bam_file,
        haplo_path=args.haplo_path,
        threads=getattr(args, 'scoring_threads', args.threads),
        score_cutoff=getattr(args, 'score_cutoff', 125),
        score_const=getattr(args, 'score_const', 50),
        read_cutoff=getattr(args, 'read_cutoff', 60),
        verbose=args.verbose
    )
    
    try:
        run_scoring(scoring_args)
        logger.info(f"✓ Step 4 completed")
    except Exception as e:
        logger.error(f"✗ Step 4 failed: {e}")
        sys.exit(1)
    
    # Step 5: Annotation - Integrate results
    logger.info("\n" + "-"*40)
    logger.info("STEP 5/6: Integrating HAPLOscan Results")
    logger.info("-"*40)
    
    annotation_args = argparse.Namespace(
        samplepath=args.output_dir,
        gene=args.gene,
        verbose=args.verbose
    )
    
    try:
        run_annotation(annotation_args)
        logger.info(f"✓ Step 5 completed")
    except Exception as e:
        logger.error(f"✗ Step 5 failed: {e}")
        sys.exit(1)
    
    # Step 6: Diploid - Phase matrix construction
    logger.info("\n" + "-"*40)
    logger.info("STEP 6/6: Diploid Haplotype Pair Selection")
    logger.info("-"*40)
    
    gene_dir = os.path.join(sample_output, args.gene)
    diploid_args = argparse.Namespace(
        gene_dir=gene_dir,
        outdir=gene_dir,
        penalty_weight=getattr(args, 'penalty_weight', 0.5),
        verbose=args.verbose
    )
    
    try:
        run_diploid(diploid_args)
        logger.info(f"✓ Step 6 completed")
    except Exception as e:
        logger.error(f"✗ Step 6 failed: {e}")
        sys.exit(1)
    
    # Final summary
    end_time = datetime.now()
    elapsed = (end_time - start_time).total_seconds()
    
    logger.info("\n" + "="*80)
    logger.info("PIPELINE COMPLETED SUCCESSFULLY")
    logger.info("="*80)
    logger.info(f"End time: {end_time.strftime('%Y-%m-%d %H:%M:%S')}")
    logger.info(f"Total time: {elapsed:.2f} seconds ({elapsed/60:.2f} minutes)")
    logger.info(f"Output directory: {sample_output}")
    logger.info(f"Results: {gene_dir}/{args.sample_id}.{args.gene}.phased.tsv")
    logger.info("="*80)


def main():
    """Main CLI entry point"""
    parser = argparse.ArgumentParser(
        description="PhaserX: Haplotype Phaser and Analysis Pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Run complete pipeline
  phaserX run --sample-id TUMOR01 --gene MUC6 \\
      --vcf-variants variants.tsv --bam tumor.bam \\
      --reference-genome hg38.fa --haplo-path /path/to/HAPLOscan \\
      --output-dir ./results

  # Run single step
  phaserX step --step 1 --sample-id TUMOR01 --gene MUC6 \\
      --vcf-variants variants.tsv --output-dir ./results

  # List available steps
  phaserX list

  # Show configuration
  phaserX config --show

Pipeline Steps:
  1. preprocessing   - Generate variant matrix from VCF
  2. seed_generation - Haplotype-aware variant grouping with BFS
  3. allele_db       - Generate allele sequence database from reference
  4. scoring         - Run HAPLOscan for allele scoring
  5. annotation      - Integrate HAPLOscan results with allele info
  6. diploid         - Select best diploid haplotype pairs
        """
    )
    
    subparsers = parser.add_subparsers(dest="command", help="Command to execute")
    
    # Run command - execute full pipeline
    run_parser = subparsers.add_parser("run", help="Run complete pipeline")
    run_parser.add_argument("--sample-id", "-s", required=True, help="Sample ID")
    run_parser.add_argument("--gene", "-g", required=True, help="Target gene name")
    run_parser.add_argument("--vcf-variants", "-v", required=True, help="VCF variant matrix file (TSV)")
    run_parser.add_argument("--bam", "-b", required=True, help="Tumor BAM file")
    run_parser.add_argument("--reference-genome", "-r", required=True, help="Reference genome FASTA file")
    run_parser.add_argument("--haplo-path", "-H", required=True, help="Path to HAPLOscan executable")
    run_parser.add_argument("--output-dir", "-o", default="./phaserX_output", help="Output directory (default: ./phaserX_output)")
    
    # Pipeline parameters
    run_parser.add_argument("--threads", "-t", type=int, default=4, help="Number of threads (default: 4)")
    run_parser.add_argument("--min-phase-ratio", type=float, default=0.2, help="Minimum phase ratio (default: 0.2)")
    run_parser.add_argument("--min-cooccur", type=int, default=3, help="Minimum co-occurrence reads (default: 3)")
    run_parser.add_argument("--padding", type=int, default=200, help="Padding for allele DB (default: 200)")
    run_parser.add_argument("--score-cutoff", type=int, default=125, help="HAPLOscan score cutoff (default: 125)")
    run_parser.add_argument("--penalty-weight", type=float, default=0.5, help="Diploid penalty weight (default: 0.5)")
    run_parser.add_argument("--no-plots", action="store_true", help="Skip generating plots")
    run_parser.add_argument("--verbose",  action="store_true", help="Enable verbose output")
    
    # Step command - run single step
    step_parser = subparsers.add_parser("step", help="Run a single pipeline step")
    step_parser.add_argument("--step", type=int, required=True, choices=[1,2,3,4,5,6], help="Step number (1-6)")
    step_parser.add_argument("--sample-id", "-s", required=True, help="Sample ID")
    step_parser.add_argument("--gene", "-g", required=True, help="Target gene name")
    step_parser.add_argument("--vcf-variants", "-v", help="VCF variant matrix file (required for step 1)")
    step_parser.add_argument("--bam", "-b", help="Tumor BAM file (required for steps 2,4)")
    step_parser.add_argument("--reference-genome", "-r", help="Reference genome FASTA (required for step 3)")
    step_parser.add_argument("--haplo-path", "-H", help="Path to HAPLOscan (required for step 4)")
    step_parser.add_argument("--output-dir", "-o", default="./phaserX_output", help="Output directory")
    step_parser.add_argument("--threads", "-t", type=int, default=4, help="Number of threads")
    step_parser.add_argument("--verbose", action="store_true", help="Enable verbose output")
    
    # List command
    list_parser = subparsers.add_parser("list", help="List pipeline steps and parameters")
    
    # Config command
    config_parser = subparsers.add_parser("config", help="Show/configure pipeline settings")
    config_parser.add_argument("--show", action="store_true", help="Show current configuration")
    config_parser.add_argument("--set", nargs=2, action="append", metavar=("KEY", "VALUE"), help="Set configuration value")
    
    args = parser.parse_args()
    
    if args.command == "run":
        run_full_pipeline(args)
    
    elif args.command == "step":
        logger = setup_logging(args.verbose)
        sample_output = os.path.join(args.output_dir, args.sample_id)
        os.makedirs(sample_output, exist_ok=True)
        
        if args.step == 1:
            if not args.vcf_variants:
                logger.error("--vcf-variants is required for step 1")
                sys.exit(1)
            
            step_args = argparse.Namespace(
                sampleID=args.sample_id,
                vcf_var=args.vcf_variants,
                output_dir=args.output_dir,
                verbose=args.verbose
            )
            run_preprocessing(step_args)
        
        elif args.step == 2:
            if not args.bam or not args.vcf_variants:
                logger.error("--bam and --vcf-variants are required for step 2")
                sys.exit(1)
            
            matrix_file = os.path.join(sample_output, f"{args.sample_id}_Matrix.tsv")
            if not os.path.exists(matrix_file):
                # Try to find the matrix file
                import glob
                matrix_files = glob.glob(os.path.join(sample_output, f"{args.sample_id}*Matrix.tsv"))
                if matrix_files:
                    matrix_file = matrix_files[0]
                else:
                    logger.error(f"Matrix file not found. Run step 1 first.")
                    sys.exit(1)
            
            step_args = argparse.Namespace(
                variant_file=matrix_file,
                bam_file=args.bam,
                output=os.path.join(sample_output, f"{args.sample_id}_{args.gene}"),
                gene=args.gene,
                min_mapq=20,
                min_base_q=20,
                min_alt_depth=5,
                min_cooccur=3,
                min_phase_ratio=0.2,
                region_padding=150,
                max_variant_distance=500,
                min_total_depth_for_ratio=5,
                no_plots=False,
                verbose=args.verbose
            )
            run_seed_generation(step_args)
        
        elif args.step == 3:
            if not args.reference_genome:
                logger.error("--reference-genome is required for step 3")
                sys.exit(1)
            
            seeds_file = os.path.join(sample_output, f"{args.sample_id}_{args.gene}_seeds.tsv")
            if not os.path.exists(seeds_file):
                logger.error(f"Seeds file not found: {seeds_file}. Run step 2 first.")
                sys.exit(1)
            
            step_args = argparse.Namespace(
                seedfile=seeds_file,
                ref=args.reference_genome,
                gene=args.gene,
                threads=args.threads,
                padding=200,
                verbose=args.verbose
            )
            run_allele_db(step_args)
        
        elif args.step == 4:
            if not args.bam or not args.haplo_path:
                logger.error("--bam and --haplo-path are required for step 4")
                sys.exit(1)
            
            step_args = argparse.Namespace(
                samplepath=args.output_dir,
                gene=args.gene,
                bamfile=args.bam,
                haplo_path=args.haplo_path,
                threads=args.threads,
                score_cutoff=125,
                score_const=50,
                read_cutoff=60,
                verbose=args.verbose
            )
            run_scoring(step_args)
        
        elif args.step == 5:
            step_args = argparse.Namespace(
                samplepath=args.output_dir,
                gene=args.gene,
                verbose=args.verbose
            )
            run_annotation(step_args)
        
        elif args.step == 6:
            gene_dir = os.path.join(sample_output, args.gene)
            step_args = argparse.Namespace(
                gene_dir=gene_dir,
                outdir=gene_dir,
                penalty_weight=0.5,
                verbose=args.verbose
            )
            run_diploid(step_args)
        
        logger.info(f"Step {args.step} completed")
    
    elif args.command == "list":
        print("""
PhaserX Pipeline Steps
====================

Step 1: preprocessing
    Input: VCF variant matrix (TSV)
    Output: Filtered variant matrix with caller information
    
Step 2: seed_generation
    Input: Variant matrix, BAM file
    Output: Haplotype groups, connection tables, seeds.tsv
    
Step 3: allele_db
    Input: seeds.tsv, Reference genome FASTA
    Output: Allele sequence databases for each seed
    
Step 4: scoring
    Input: Allele databases, Tumor BAM, HAPLOscan
    Output: HAPLOscan results for each seed
    
Step 5: annotation
    Input: HAPLOscan results, allele info files
    Output: Integrated result tables
    
Step 6: diploid
    Input: Integrated results from step 5
    Output: Phased variant TSV with diploid haplotypes

Configuration Parameters
========================
--min-phase-ratio    : Minimum phase ratio for variant connection (0.2)
--min-cooccur        : Minimum reads for co-occurrence (3)
--padding            : Padding for allele DB extraction (200 bp)
--score-cutoff       : HAPLOscan score threshold (125)
--penalty-weight     : Conflict penalty for diploid selection (0.5)
        """)
    
    elif args.command == "config":
        config_file = os.path.expanduser("~/.phaserX_config")
        
        if args.show:
            if os.path.exists(config_file):
                import json
                with open(config_file, 'r') as f:
                    config = json.load(f)
                print("Current PhaserX configuration:")
                for key, value in config.items():
                    print(f"  {key}: {value}")
            else:
                print("No configuration file found. Using defaults.")
                print("Default configuration:")
                print("  threads: 4")
                print("  min_phase_ratio: 0.2")
                print("  min_cooccur: 3")
                print("  padding: 200")
                print("  score_cutoff: 125")
                print("  penalty_weight: 0.5")
        
        elif args.set:
            import json
            config = {}
            if os.path.exists(config_file):
                with open(config_file, 'r') as f:
                    config = json.load(f)
            
            for key, value in args.set:
                config[key] = value
                print(f"Set {key} = {value}")
            
            with open(config_file, 'w') as f:
                json.dump(config, f, indent=2)
            
            print(f"Configuration saved to {config_file}")
    
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
