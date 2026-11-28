#!/bin/bash
# Run GCTA GREML with a local ±1Mb GRM for one 5hmC peak (all-peaks run).
# Called by slurm_06_all.sh as array job.
#
# OFFSET env var (default 0): peak_list_all.tsv line = OFFSET + SLURM_ARRAY_TASK_ID

set -euo pipefail

BASE_DIR="<PROJECT_DIR>/01ENModel/03_heritability"
RESULTS="${BASE_DIR}/results"
GENO="<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants"

IDX=$(( ${OFFSET:-0} + SLURM_ARRAY_TASK_ID ))
LINE=$(tail -n +2 "${RESULTS}/peak_list_all.tsv" | sed -n "${IDX}p")
PEAK=$(echo  "${LINE}" | cut -f1)
CHR=$(echo   "${LINE}" | cut -f3)
START=$(echo "${LINE}" | cut -f4)
END=$(echo   "${LINE}" | cut -f5)

if [ -z "${PEAK}" ]; then
  echo "No peak at index ${IDX} — exiting."
  exit 0
fi

PHE="${RESULTS}/pheno_all/${PEAK}.phe"
OUT="${RESULTS}/herit/local_all/${PEAK}"
TMP="${RESULTS}/herit/local_all/tmp_${PEAK}"

if [ ! -f "${PHE}" ]; then
  echo "ERROR: ${PHE} not found — run 01_prepare_pheno_all.R first." >&2
  exit 1
fi

if [ -f "${OUT}.hsq" ]; then
  echo "Already done: ${OUT}.hsq — skipping."
  exit 0
fi

WIN_START=$(( START > 1000000 ? START - 1000000 : 1 ))
WIN_END=$(( END + 1000000 ))

mkdir -p "${TMP}"

module load plink/1.90b6.21
module load gcta/1.94

echo "=== GREML local ±1Mb (all): ${PEAK} (chr${CHR}:${WIN_START}-${WIN_END}) ==="

plink \
  --bfile "${GENO}" \
  --chr   "${CHR}" \
  --from-bp "${WIN_START}" \
  --to-bp   "${WIN_END}" \
  --make-bed \
  --out   "${TMP}/${PEAK}" \
  --silent

N_SNPS=$(wc -l < "${TMP}/${PEAK}.bim")
echo "Local SNPs: ${N_SNPS}"

if [ "${N_SNPS}" -lt 10 ]; then
  echo "WARNING: fewer than 10 SNPs in local window for ${PEAK} — skipping GREML."
  rm -rf "${TMP}"
  exit 0
fi

gcta \
  --bfile "${TMP}/${PEAK}" \
  --make-grm \
  --out   "${TMP}/grm_${PEAK}" \
  --thread-num 4

if ! gcta \
  --grm  "${TMP}/grm_${PEAK}" \
  --pheno "${PHE}" \
  --reml \
  --reml-no-constrain \
  --out  "${OUT}" \
  --thread-num 1; then
  echo "WARNING: GCTA REML did not converge for ${PEAK}."
  rm -rf "${TMP}"
  exit 0
fi

echo "Done: ${OUT}.hsq"

rm -rf "${TMP}"
