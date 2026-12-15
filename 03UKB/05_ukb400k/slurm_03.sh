#!/bin/bash
#SBATCH --job-name=ukb4_pred
#SBATCH --array=1-22
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/slurm_03_%A_%a.out
#SBATCH --partition=spill
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
module load plink/2.00
Rscript 03_predict_chr.R
