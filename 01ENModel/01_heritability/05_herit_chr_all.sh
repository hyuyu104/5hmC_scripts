#!/bin/bash
# Run GCTA GREML with the chromosome-wide GRM for one 5hmC peak (all-peaks run).
# Called by slurm_05_all.sh as array job.
#
# OFFSET env var (default 0): peak_list_all.tsv line = OFFSET + SLURM_ARRAY_TASK_ID

set -euo pipefail

BASE_DIR="<PROJECT_DIR>/01ENModel/03_heritability"
RESULTS="${BASE_DIR}/results"

IDX=$(( ${OFFSET:-0} + SLURM_ARRAY_TASK_ID ))
LINE=$(tail -n +2 "${RESULTS}/peak_list_all.tsv" | sed -n "${IDX}p")
PEAK=$(echo "${LINE}" | cut -f1)
CHR=$(echo  "${LINE}" | cut -f3)

if [ -z "${PEAK}" ]; then
  echo "No peak at index ${IDX} — exiting."
  exit 0
fi

PHE="${RESULTS}/pheno_all/${PEAK}.phe"
GRM="${RESULTS}/grm/chr${CHR}"
OUT="${RESULTS}/herit/chr_all/${PEAK}"

if [ ! -f "${PHE}" ]; then
  echo "ERROR: ${PHE} not found — run 01_prepare_pheno_all.R first." >&2
  exit 1
fi
if [ ! -f "${GRM}.grm.bin" ]; then
  echo "ERROR: ${GRM}.grm.bin not found — run 03_make_chr_grm.sh first." >&2
  exit 1
fi

if [ -f "${OUT}.hsq" ]; then
  echo "Already done: ${OUT}.hsq — skipping."
  exit 0
fi

module load gcta/1.94

echo "=== GREML chr${CHR}-wide (all): ${PEAK} ==="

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
