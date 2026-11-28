#!/bin/bash
#SBATCH --job-name=ukb_coverage
#SBATCH --partition=spill
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_02_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 02_coverage_report.R
