#!/bin/bash
#SBATCH --job-name=anc_continuous
#SBATCH --partition=spill
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_05_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 05_assoc_continuous_ancestry.R
