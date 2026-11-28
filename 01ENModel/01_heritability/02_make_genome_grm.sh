#!/bin/bash
# Build genome-wide GRM from the ROSMAP raw QC'd PLINK genotype.
# Output: results/grm/genome.grm.bin, .grm.N.bin, .grm.id
# Called by slurm_02.sh (single job, no array).

set -euo pipefail

BASE_DIR="<PROJECT_DIR>/01ENModel/03_heritability"
GENO="<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants"
OUT="${BASE_DIR}/results/grm/genome"

mkdir -p "${BASE_DIR}/results/grm"

module load gcta/1.94

echo "=== Building genome-wide GRM ==="
echo "Genotype: ${GENO}"
echo "Output:   ${OUT}"
date

gcta \
  --bfile "${GENO}" \
  --make-grm \
  --out "${OUT}" \
  --thread-num 8

echo "Done: ${OUT}.grm.bin"
date
