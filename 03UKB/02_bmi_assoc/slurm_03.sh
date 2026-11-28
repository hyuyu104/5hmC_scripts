#!/bin/bash
#SBATCH --job-name=ukb_combine
#SBATCH --partition=spill
#SBATCH --mem=64G
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_03_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 03_combine_pred.R
