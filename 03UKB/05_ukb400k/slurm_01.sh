#!/bin/bash
#SBATCH --job-name=ukb4_sample
#SBATCH --partition=spill
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_01_%j.out
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
Rscript 01_build_sample.R
