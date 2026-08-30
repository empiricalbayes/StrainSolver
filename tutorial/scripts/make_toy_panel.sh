#!/usr/bin/env bash
set -euo pipefail

TUTORIAL=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
REF="$TUTORIAL/reference_genome/ref_toy.fasta"
BAM="$TUTORIAL/sample_bam/toy_sample.bam"
VCF_DIR="$TUTORIAL/sample_vcf"
PANEL_DIR="$TUTORIAL/panel"
VCF="$VCF_DIR/toy_variants.vcf.gz"
PANEL="$PANEL_DIR/toy_panel.tsv"

mkdir -p "$VCF_DIR" "$PANEL_DIR"

[[ -s "$REF" ]] || { echo "Missing $REF" >&2; exit 1; }
[[ -s "$BAM" ]] || { echo "Missing $BAM" >&2; exit 1; }
[[ -s "$BAM.bai" ]] || { echo "Missing $BAM.bai" >&2; exit 1; }

bcftools mpileup "$BAM" \
  -q 1 -Q 10 -d 10000 \
  -f "$REF" \
  -a FORMAT/AD,FORMAT/DP \
  -Ou \
| bcftools call -m -A -v -Ou \
| bcftools view -v snps -Ou \
| bcftools filter -m x -s LowQual -e 'QUAL<=20' \
  -Oz -o "$VCF"

# Give the tutorial VCF a stable, human-readable sample name.
TMP_VCF="$VCF_DIR/toy_variants.reheader.vcf.gz"
bcftools reheader -n toy_sample -o "$TMP_VCF" "$VCF"
mv "$TMP_VCF" "$VCF"
bcftools index -f "$VCF"

{
  printf '#CHROM\tPOS\n'
  bcftools query -f '%CHROM\t%POS\n' "$VCF"
} > "$PANEL"

echo "Created: $VCF"
echo "Created: $PANEL"
echo "VCF SNPs: $(bcftools view -H "$VCF" | wc -l)"
echo "Panel positions: $(grep -vc '^#' "$PANEL")"
