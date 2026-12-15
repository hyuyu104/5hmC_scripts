#!/bin/bash
#SBATCH --job-name=ukb4_step2
#SBATCH --array=1-2
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=8
#SBATCH --output=logs/slurm_06_%A_%a.out
#SBATCH --partition=spill
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
# REGENIE step 2: test each predicted-5hmC pseudo-variant (04_make_pgen.R).
# Binary traits: Firth correction (approximate) for p < 0.01.
set -euo pipefail
mkdir -p logs
module load regenie/4.1
R=<PROJECT_DIR>/03UKB/05_ukb400k/results
if [ "$SLURM_ARRAY_TASK_ID" -eq 1 ]; then T=qt; FLAG="--qt"; else T=bt; FLAG="--bt --firth --approx --pThresh 0.01"; fi
regenie --step 2 $FLAG \
  --pgen $R/pgen/pred5hmc \
  --phenoFile $R/regenie_pheno_${T}.tsv \
  --covarFile $R/regenie_covar.tsv \
  --pred $R/regenie/step1_${T}_pred.list \
  --bsize 400 --minMAC 1 --threads 8 \
  --out $R/regenie/step2_${T}
