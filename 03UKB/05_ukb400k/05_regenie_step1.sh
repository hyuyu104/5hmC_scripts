#!/bin/bash
#SBATCH --job-name=ukb4_step1
#SBATCH --array=1-2
#SBATCH --mem=96G
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=16
#SBATCH --output=logs/slurm_05_%A_%a.out
#SBATCH --partition=spill
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
# REGENIE step 1 (whole-genome ridge regression on the 174,957 pruned array SNPs;
# accounts for relatedness and polygenic background via LOCO predictions).
# Task 1 = quantitative traits (INT residuals), task 2 = binary traits.
set -euo pipefail
mkdir -p logs
module load regenie/4.1
R=<PROJECT_DIR>/03UKB/05_ukb400k/results
mkdir -p $R/regenie $R/regenie/tmp
if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then T=qt; FLAG=--qt; else T=bt; FLAG=--bt; fi
[ -f $R/regenie/step1_${T}_pred.list ] && { echo "exists - skipping"; exit 0; }
regenie --step 1 $FLAG \
  --bed $R/step1_geno/ukb_step1 \
  --phenoFile $R/regenie_pheno_${T}.tsv \
  --covarFile $R/regenie_covar.tsv \
  --bsize 1000 --lowmem --lowmem-prefix $R/regenie/tmp/${T} \
  --threads 16 --gz \
  --out $R/regenie/step1_${T}
