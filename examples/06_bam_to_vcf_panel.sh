#!/usr/bin/env bash
set -euo pipefail

REPO=/path/to/StrainSolver
REF=/path/to/reference.fasta
CONTIG=NC_000962.3
BAM_DIR=/path/to/bam_folder
VCF_DIR=/path/to/vcf_folder
PANEL="$REPO/panel/tbtyper_targets_NC000962.tsv"
STRAINSOLVER="$REPO/scripts/strainsolver.py"

python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --bam_file_loc "$BAM_DIR" \
  --output_root results_bam_to_vcf_panel \
  --genome_name "$CONTIG" \
  --preprocess_vcf \
  --panel_file "$PANEL" \
  --criterion bic \
  --max_k 4 \
  --min_threshold 0.05 \
  --alt_frac_threshold 0.10 \
  --init_method jenks \
  --model binomial
