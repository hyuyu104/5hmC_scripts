#!/bin/bash
#SBATCH --job-name=anc_plots
#SBATCH --partition=spill
#SBATCH --mem=32G
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_06_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 06_plots.R
