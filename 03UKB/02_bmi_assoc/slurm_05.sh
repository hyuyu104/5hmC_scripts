#!/bin/bash
#SBATCH --job-name=ukb_plots
#SBATCH --partition=spill
#SBATCH --mem=16G
#SBATCH --time=0:30:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_05_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 05_plots.R
