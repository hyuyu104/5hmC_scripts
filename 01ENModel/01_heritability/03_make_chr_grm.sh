#!/bin/bash
# Build per-chromosome GRM.
# Called by slurm_03.sh as array job (SLURM_ARRAY_TASK_ID = chromosome 1-22).
# Output: results/grm/chr{N}.grm.bin, .grm.N.bin, .grm.id

set -euo pipefail

CHR=${SLURM_ARRAY_TASK_ID}
BASE_DIR="<PROJECT_DIR>/01ENModel/03_heritability"
GENO="<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants"
OUT="${BASE_DIR}/results/grm/chr${CHR}"

mkdir -p "${BASE_DIR}/results/grm"

module load gcta/1.94

echo "=== Building chr${CHR} GRM ==="
date

gcta \
  --bfile "${GENO}" \
  --chr "${CHR}" \
  --make-grm \
  --out "${OUT}" \
  --thread-num 4

echo "Done: ${OUT}.grm.bin"
date
