#!/usr/bin/env bash
set -euo pipefail

# Defaults
MIXES_ROOT=""
OUT_ROOT=""
JOBS=1
GENOME_FILE=""
GENOME_NAME="NC_000962.3"
CRITERION="bic"
MAX_K=6
MIN_THRESH=0.05
ALT_FRAC_THRESH=0.05
PIPE_SCRIPT="scripts/strain_em_pipeline.py"

# Parse flags
while [[ $# -gt 0 ]]; do
  case "$1" in
    --input)              MIXES_ROOT="$2"; shift 2;;
    --output)             OUT_ROOT="$2"; shift 2;;
    --jobs)               JOBS="$2"; shift 2;;
    --ref)                GENOME_FILE="$2"; shift 2;;
    --genome-name)        GENOME_NAME="$2"; shift 2;;
    --criterion)          CRITERION="$2"; shift 2;;
    --max-k)              MAX_K="$2"; shift 2;;
    --min-threshold)      MIN_THRESH="$2"; shift 2;;
    --alt-frac-threshold) ALT_FRAC_THRESH="$2"; shift 2;;
    --alt-freq-min)       ALT_FRAC_THRESH="$2"; shift 2;;
    -h|--help)
      echo "Usage: bash scripts/strainsolver_run.sh --input <path> --output <path> --jobs <n> --ref <fasta> [options]"
      exit 0;;
    *) echo "[WARN] Unknown arg: $1"; shift;;
  esac
done

# Validation
if [[ -z "$MIXES_ROOT" || -z "$OUT_ROOT" || -z "$GENOME_FILE" ]]; then
  echo "[ERROR] Missing required arguments: --input, --output, or --ref" >&2
  exit 1
fi
[[ -f "$GENOME_FILE" ]] || { echo "[ERROR] Genome file not found: $GENOME_FILE" >&2; exit 1; }
[[ -f "$PIPE_SCRIPT"  ]] || { echo "[ERROR] Pipeline not found: $PIPE_SCRIPT" >&2; exit 1; }

GENOME_LEN=$(awk '/^>/ {next} {gsub(/\r/,""); L+=length($0)} END{print L+0}' "$GENOME_FILE")

echo "[CONF] MIXES_ROOT=${MIXES_ROOT}"
echo "[CONF] OUT_ROOT=${OUT_ROOT}"
echo "[CONF] GENOME_FILE=${GENOME_FILE}"
echo "[CONF] GENOME_NAME=${GENOME_NAME}  GENOME_LEN=${GENOME_LEN}"
echo "[CONF] MAX_K=${MAX_K}  CRITERION=${CRITERION}  MIN_THRESH=${MIN_THRESH}  ALT_FRAC=${ALT_FRAC_THRESH}  JOBS=${JOBS}"
echo "[CONF] PIPE_SCRIPT=${PIPE_SCRIPT}"

mkdir -p "$OUT_ROOT"

# Collect samples
declare -a SAMPLES=()
while IFS= read -r -d '' fb; do
  base="$(basename "$(dirname "$fb")")"
  SAMPLES+=("$base|$fb")
done < <(find "$MIXES_ROOT" -type f -name "sample.bam" -print0)
while IFS= read -r -d '' fb; do
  base="$(basename "$fb" .bam)"
  SAMPLES+=("$base|$fb")
done < <(find "$MIXES_ROOT" -maxdepth 1 -type f -name "*.bam" -print0)

TOTAL=${#SAMPLES[@]}
echo "[INFO] Found ${TOTAL} BAM files."

run_one() {
  local idx="$1" total="$2" rec="$3"
  local sample="${rec%%|*}"
  local bam="${rec#*|}"
  local outdir="${OUT_ROOT}/${sample}"
  local est="${outdir}/estimated_parameters.txt"
  local mtab="${outdir}/model_selection_table.tsv"
  local poly="${outdir}/polymorphic_sites.txt"

  mkdir -p "$outdir"
  printf "[%d/%d] %s: start\n" "$idx" "$total" "$sample"

  local stage="${outdir}/.stage"
  rm -rf "$stage"; mkdir -p "$stage"
  ln -sf "$(realpath "$bam")" "${stage}/${sample}.bam"
  [[ -s "${bam}.bai" ]] && ln -sf "$(realpath "${bam}.bai")" "${stage}/${sample}.bam.bai"

  if [[ -s "$poly" ]]; then
    printf "[%d/%d] %s: SNPs -> reuse existing polymorphic_sites.txt\n" "$idx" "$total" "$sample"
  else
    printf "[%d/%d] %s: SNPs -> creating polymorphic_sites.txt\n" "$idx" "$total" "$sample"
  fi
  printf "[%d/%d] %s: EM -> running k=2..%s (criterion=%s)\n" "$idx" "$total" "$sample" "$MAX_K" "$CRITERION"

  python "$PIPE_SCRIPT" \
    --genome_file "$GENOME_FILE" \
    --bam_file_loc "$stage" \
    --output_root "$OUT_ROOT" \
    --genome_name "$GENOME_NAME" \
    --genome_len "$GENOME_LEN" \
    --criterion "$CRITERION" \
    --max_k "$MAX_K" \
    --min_threshold "$MIN_THRESH" \
    --alt_frac_threshold "$ALT_FRAC_THRESH" \
    >/dev/null

  # Must exist now
  if [[ ! -s "$est" ]]; then
    printf "[%d/%d] %s: FAIL -> no estimated_parameters.txt\n" "$idx" "$total" "$sample"
    return 0
  fi

  # Parse k, pi, alpha
  local K PI ALPHA
  K="$(awk -F':' '/^haplotypes:/ {gsub(/[ \t]/,"",$2); print $2}' "$est")"
  PI="$(awk -F':' '/^pi:/ {sub(/^pi:[ \t]*/,""); gsub(/[ \t]+/,", "); print}' "$est")"
  ALPHA="$(awk -F':' '/^alpha:/ {sub(/^alpha:[ \t]*/,""); gsub(/[ \t]+/,", "); print}' "$est")"

  # Parse n_sites from estimated file; if missing, fallback to TSV; then to raw poly count
  local NS
  NS="$(awk -F':' '/^n_sites:/ {gsub(/[ \t]/,"",$2); print $2}' "$est" || true)"
  if [[ -z "${NS}" || "${NS}" == "NA" ]]; then
    if [[ -s "$mtab" ]]; then
      NS="$(awk 'NR>1 && $7!="" {print $7; exit}' "$mtab" || true)"
    fi
  fi
  if [[ -z "${NS}" || "${NS}" == "NA" ]]; then
    if [[ -s "$poly" ]]; then
      NS="$(wc -l < "$poly" | awk "{print \$1}")"
    else
      NS="NA"
    fi
  fi

  if [[ -z "$K" || "$K" == "0" ]]; then
    K="1"; PI="1.00000000"; ALPHA="1.00000000"
    printf "[%d/%d] %s: DONE -> k=1  pi=1.00000000  alpha=1.00000000  n_sites=%s  (no mixture detected)\n" "$idx" "$total" "$sample" "$NS"
  elif [[ "$K" == "1" ]]; then
    printf "[%d/%d] %s: DONE -> k=1  pi=1.00000000  alpha=1.00000000  n_sites=%s  (no mixture detected)\n" "$idx" "$total" "$sample" "$NS"
  else
    printf "[%d/%d] %s: DONE -> k=%s  pi=%s  alpha=%s  n_sites=%s\n" "$idx" "$total" "$sample" "$K" "$PI" "$ALPHA" "$NS"
  fi
}

export -f run_one
export PIPE_SCRIPT GENOME_FILE GENOME_NAME GENOME_LEN OUT_ROOT CRITERION MAX_K MIN_THRESH ALT_FRAC_THRESH

i=0
for rec in "${SAMPLES[@]}"; do
  i=$((i+1))
  printf "%s|%s|%s\n" "$i" "$TOTAL" "$rec"
done | xargs -P "$JOBS" -n1 -I{} bash -c '
  IFS="|" read -r idx tot rec <<< "{}"
  run_one "$idx" "$tot" "$rec"
'

echo "[DONE] strainsolver runs -> ${OUT_ROOT}"

