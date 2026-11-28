#!/bin/bash
# Submit heritability jobs for ALL 189,308 5hmC peaks.
#
# Prerequisites:
#   1. Run step 01_all first: sbatch slurm_01_all.sh
#   2. After it completes, run this script: bash submit_all_peaks.sh
#
# GRM files (results/grm/genome.* and results/grm/chr{1-22}.*) are reused from
# the existing 1,579-peak pipeline.  If they don't exist yet, this script submits
# slurm_02.sh and slurm_03.sh automatically.
#
# Batching: the HPC cluster MaxArraySize=1000. With 189,308 peaks, ~190 array jobs are
# submitted per GREML step (04, 05, 06), each covering 1,000 peaks via OFFSET.
# The combine job (07_all) depends on ALL of these via afterok.
#
# Run from: <PROJECT_DIR>/01ENModel/03_heritability

set -euo pipefail

PEAK_LIST="results/peak_list_all.tsv"
if [ ! -f "${PEAK_LIST}" ]; then
  echo "ERROR: ${PEAK_LIST} not found." >&2
  echo "Run step 01_all first:  sbatch slurm_01_all.sh" >&2
  echo "Then re-run this script after step 01_all completes." >&2
  exit 1
fi

N=$(tail -n +2 "${PEAK_LIST}" | wc -l)
echo "Peak count: ${N}  (submitting in batches of 1000)"

BATCH=1000
N_BATCHES=$(( (N + BATCH - 1) / BATCH ))
echo "Batches per GREML step: ${N_BATCHES}"

mkdir -p logs results/herit/genome_all results/herit/chr_all results/herit/local_all results/summary

# ── GRM jobs ──────────────────────────────────────────────────────────────────
JOB2=""
JOB3=""

if [ -f "results/grm/genome.grm.bin" ]; then
  echo "Genome GRM already exists — skipping slurm_02.sh."
else
  JOB2=$(sbatch --parsable slurm_02.sh)
  echo "  slurm_02 submitted: job ${JOB2}  (genome GRM)"
fi

if [ -f "results/grm/chr1.grm.bin" ]; then
  echo "Chr GRMs already exist — skipping slurm_03.sh."
else
  JOB3=$(sbatch --parsable slurm_03.sh)
  echo "  slurm_03 submitted: job ${JOB3}  (chr GRMs, array 1-22)"
fi

# ── Step 01_all ───────────────────────────────────────────────────────────────
JOB1=""
read -r -p "Has step 01_all (slurm_01_all.sh) already completed successfully? [y/N] " done01
if [[ "${done01}" =~ ^[Yy] ]]; then
  echo "  slurm_01_all already complete — skipping re-submission."
else
  JOB1=$(sbatch --parsable slurm_01_all.sh)
  echo "  slurm_01_all submitted: job ${JOB1}"
fi

# ── Helper: build --dependency string ─────────────────────────────────────────
build_dep() {
  local deps=()
  for j in "$@"; do
    [ -n "${j}" ] && deps+=("afterok:${j}")
  done
  if [ ${#deps[@]} -gt 0 ]; then
    echo "--dependency=$(IFS=,; echo "${deps[*]}")"
  fi
}

# ── Submit GREML arrays in batches ────────────────────────────────────────────
# Collect all array job IDs for the combine-step dependency.
ALL_JOB4=()
ALL_JOB5=()
ALL_JOB6=()

echo ""
echo "Submitting ${N_BATCHES} batches for each GREML step (04=genome, 05=chr, 06=local)..."

for BATCH_IDX in $(seq 1 "${N_BATCHES}"); do
  START=$(( (BATCH_IDX - 1) * BATCH + 1 ))
  REMAINING=$(( N - START + 1 ))
  SIZE=$(( REMAINING < BATCH ? REMAINING : BATCH ))
  OFFSET=$(( START - 1 ))

  DEP4=$(build_dep "${JOB1}" "${JOB2}")
  J4=$(sbatch --parsable ${DEP4} \
       --array=1-${SIZE} \
       --export=ALL,OFFSET=${OFFSET} \
       slurm_04_all.sh)
  ALL_JOB4+=("${J4}")

  DEP5=$(build_dep "${JOB1}" "${JOB3}")
  J5=$(sbatch --parsable ${DEP5} \
       --array=1-${SIZE} \
       --export=ALL,OFFSET=${OFFSET} \
       slurm_05_all.sh)
  ALL_JOB5+=("${J5}")

  DEP6=$(build_dep "${JOB1}")
  J6=$(sbatch --parsable ${DEP6} \
       --array=1-${SIZE} \
       --export=ALL,OFFSET=${OFFSET} \
       slurm_06_all.sh)
  ALL_JOB6+=("${J6}")

  if (( BATCH_IDX % 10 == 0 )) || (( BATCH_IDX == N_BATCHES )); then
    echo "  Batch ${BATCH_IDX}/${N_BATCHES}: peaks ${START}-$((START+SIZE-1))  offset=${OFFSET}  jobs 04=${J4} 05=${J5} 06=${J6}"
  fi
done

# ── Combine step ──────────────────────────────────────────────────────────────
# Build dependency on ALL array jobs from steps 04, 05, 06.
ALL_GREML_JOBS=("${ALL_JOB4[@]}" "${ALL_JOB5[@]}" "${ALL_JOB6[@]}")
DEP7_PARTS=()
for j in "${ALL_GREML_JOBS[@]}"; do
  DEP7_PARTS+=("afterany:${j}")
done
DEP7_STR="--dependency=$(IFS=,; echo "${DEP7_PARTS[*]}")"

JOB7=$(sbatch --parsable ${DEP7_STR} slurm_07_all.sh)
echo ""
echo "  slurm_07_all submitted: job ${JOB7}  (combine results)"
echo ""
echo "Total array jobs submitted: $((N_BATCHES * 3)) (${N_BATCHES} × genome, chr, local)"
echo "Monitor with:  squeue -u \$USER"
echo "Final output:  results/summary/heritability_all_results.tsv  (ready after job ${JOB7})"
