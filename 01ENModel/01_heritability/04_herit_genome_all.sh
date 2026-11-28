#!/bin/bash
# Run GCTA GREML with the genome-wide GRM for one 5hmC peak (all-peaks run).
# Called by slurm_04_all.sh as array job.
#
# OFFSET env var (default 0): peak_list_all.tsv line = OFFSET + SLURM_ARRAY_TASK_ID

set -euo pipefail

BASE_DIR="<PROJECT_DIR>/01ENModel/03_heritability"
RESULTS="${BASE_DIR}/results"

IDX=$(( ${OFFSET:-0} + SLURM_ARRAY_TASK_ID ))
PEAK=$(tail -n +2 "${RESULTS}/peak_list_all.tsv" | sed -n "${IDX}p" | cut -f1)

if [ -z "${PEAK}" ]; then
  echo "No peak at index ${IDX} — exiting."
  exit 0
fi

PHE="${RESULTS}/pheno_all/${PEAK}.phe"
GRM="${RESULTS}/grm/genome"
OUT="${RESULTS}/herit/genome_all/${PEAK}"

if [ ! -f "${PHE}" ]; then
  echo "ERROR: ${PHE} not found — run 01_prepare_pheno_all.R first." >&2
  exit 1
fi

if [ -f "${OUT}.hsq" ]; then
  echo "Already done: ${OUT}.hsq — skipping."
  exit 0
fi

module load gcta/1.94

echo "=== GREML genome-wide (all): ${PEAK} ==="

if ! gcta \
  --grm "${GRM}" \
  --pheno "${PHE}" \
  --reml \
  --reml-no-constrain \
  --out "${OUT}" \
  --thread-num 1; then
  echo "WARNING: GCTA REML did not converge for ${PEAK}."
  exit 0
fi

echo "Done: ${OUT}.hsq"
