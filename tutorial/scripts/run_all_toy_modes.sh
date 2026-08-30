#!/usr/bin/env bash
set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
TUTORIAL="$REPO/tutorial"
STRAINSOLVER="$REPO/scripts/strainsolver.py"
REF="$TUTORIAL/reference_genome/ref_toy.fasta"
BAM_DIR="$TUTORIAL/sample_bam"
VCF_DIR="$TUTORIAL/sample_vcf"
PANEL="$TUTORIAL/panel/toy_panel.tsv"
OUT="$TUTORIAL/output"

samtools faidx "$REF"
CONTIG=$(cut -f1 "$REF.fai" | head -1)
FASTA_LEN=$(cut -f2 "$REF.fai" | head -1)
BAM_SQ=$(samtools view -H "$BAM_DIR/toy_sample.bam" | awk -F'\t' '/^@SQ/{sn="";ln=""; for(i=1;i<=NF;i++){if($i~/^SN:/)sn=substr($i,4); if($i~/^LN:/)ln=substr($i,4)}; print sn"\t"ln; exit}')
BAM_CONTIG=$(printf '%s\n' "$BAM_SQ" | cut -f1)
BAM_LEN=$(printf '%s\n' "$BAM_SQ" | cut -f2)

if [[ "$CONTIG" != "$BAM_CONTIG" || "$FASTA_LEN" != "$BAM_LEN" ]]; then
  echo "FASTA/BAM mismatch:" >&2
  echo "  FASTA: $CONTIG $FASTA_LEN" >&2
  echo "  BAM:   $BAM_CONTIG $BAM_LEN" >&2
  exit 1
fi

echo "Reference check passed: $CONTIG ($FASTA_LEN bp)"

"$TUTORIAL/scripts/make_toy_panel.sh"
rm -rf "$OUT"
mkdir -p "$OUT"

COMMON=(
  --genome_file "$REF"
  --genome_name "$CONTIG"
  --criterion bic
  --max_k 4
  --min_threshold 0.05
  --alt_frac_threshold 0.10
  --init_method jenks
  --model binomial
)

echo '=== 1/6 Direct BAM ==='
python "$STRAINSOLVER" "${COMMON[@]}" --bam_file_loc "$BAM_DIR" --output_root "$OUT/01_bam"

echo '=== 2/6 User-provided VCF ==='
python "$STRAINSOLVER" "${COMMON[@]}" --vcf_file_loc "$VCF_DIR" --output_root "$OUT/02_vcf"

echo '=== 3/6 BAM -> VCF ==='
python "$STRAINSOLVER" "${COMMON[@]}" --bam_file_loc "$BAM_DIR" --preprocess_vcf --output_root "$OUT/03_bam_to_vcf"

echo '=== 4/6 BAM + panel ==='
python "$STRAINSOLVER" "${COMMON[@]}" --bam_file_loc "$BAM_DIR" --panel_file "$PANEL" --output_root "$OUT/04_bam_panel"

echo '=== 5/6 VCF + panel ==='
python "$STRAINSOLVER" "${COMMON[@]}" --vcf_file_loc "$VCF_DIR" --panel_file "$PANEL" --output_root "$OUT/05_vcf_panel"

echo '=== 6/6 BAM -> VCF + panel ==='
python "$STRAINSOLVER" "${COMMON[@]}" --bam_file_loc "$BAM_DIR" --preprocess_vcf --panel_file "$PANEL" --output_root "$OUT/06_bam_to_vcf_panel"

echo '=== Optional Beta-Binomial BAM run ==='
python "$STRAINSOLVER" \
  --genome_file "$REF" \
  --genome_name "$CONTIG" \
  --bam_file_loc "$BAM_DIR" \
  --output_root "$OUT/07_beta_binomial" \
  --criterion bic --max_k 4 --min_threshold 0.05 --alt_frac_threshold 0.10 \
  --init_method jenks --model beta-binomial

echo "All toy workflows completed. Results are under $OUT"
echo "To compare these outputs with the validated reference values, run:"
echo "  python tutorial/scripts/verify_toy_results.py"
