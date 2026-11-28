#!/bin/bash
# Resubmit the 6 missed step-06 local heritability batches and rerun combine.
set -euo pipefail
cd <PROJECT_DIR>/01ENModel/03_heritability

N=189308
BATCH=1000
JIDS_FILE="results/wave_jids.txt"
RETRY_JIDS=()

for OFFSET_VAL in 39000 49000 59000 69000 79000 89000; do
  REMAINING=$(( N - OFFSET_VAL ))
  SIZE=$(( REMAINING < BATCH ? REMAINING : BATCH ))
  echo "Submitting offset=${OFFSET_VAL}, array size=${SIZE}..."
  R=$(sbatch --parsable --array=1-${SIZE} --export=ALL,OFFSET=${OFFSET_VAL} slurm_06_all.sh) || R=""
  if [ -n "$R" ]; then
    echo "  Submitted: job ${R}"
    echo "$R" >> "$JIDS_FILE"
    RETRY_JIDS+=("$R")
  else
    echo "  WARN: submit failed for offset=${OFFSET_VAL}"
  fi
done

if [ ${#RETRY_JIDS[@]} -eq 0 ]; then
  echo "ERROR: No retry jobs submitted." >&2
  exit 1
fi

# Build dependency string
DEP=""
for j in "${RETRY_JIDS[@]}"; do DEP="${DEP},afterany:${j}"; done
DEP="${DEP:1}"

JOB7=$(sbatch --parsable --dependency="${DEP}" slurm_07_all.sh)
echo "Combine re-submitted: job ${JOB7} (depends on ${#RETRY_JIDS[@]} retry jobs)"
echo "Final output: results/summary/heritability_all_results.tsv"
