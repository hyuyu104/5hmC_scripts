#!/bin/bash
#SBATCH --job-name=ukb_covariates
#SBATCH --partition=spill
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_01_%j.out

module load r/4.5.0

mkdir -p logs
Rscript 01_extract_covariates.R
