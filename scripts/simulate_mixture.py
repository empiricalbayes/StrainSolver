#!/usr/bin/env bash
set -euo pipefail

# --- CONFIGURATION ---
FASTA="reference_genome/H37Rv.fasta"
BAM="sample_bam/unused/ERR190340_sorted.bam"
OUT_FASTA="reference_genome/ref_toy.fasta"
OUT_BAM="sample_bam/toy_sample.bam"
LEN=100000        # length of region to extract (bp)
SEED=42

# --- DERIVE RANDOM REGION ---
if [[ $SEED -ne 0 ]]; then
  RANDOM=$SEED
fi

# get genome length
GENOME_LEN=$(grep -v "^>" "$FASTA" | wc -m)
START=$(( RANDOM % (GENOME_LEN - LEN + 1) + 1 ))
END=$(( START + LEN - 1 ))
CONTIG=$(grep "^>" "$FASTA" | head -1 | cut -d' ' -f1 | tr -d '>')

echo "[INFO] Extracting region ${CONTIG}:${START}-${END} (${LEN} bp)"

# --- 1️⃣ Extract FASTA region ---
samtools faidx "$FASTA" "${CONTIG}:${START}-${END}" > "$OUT_FASTA"

# --- 2️⃣ Extract BAM region ---
samtools view -b "$BAM" "${CONTIG}:${START}-${END}" \
  | samtools sort -o "$OUT_BAM"
samtools index "$OUT_BAM"

# --- 3️⃣ Print summary ---
ls -lh "$OUT_FASTA" "$OUT_BAM"
samtools idxstats "$OUT_BAM" | head
echo "[✅] Toy subset created successfully."
echo "    FASTA: $OUT_FASTA"
echo "    BAM:   $OUT_BAM"

