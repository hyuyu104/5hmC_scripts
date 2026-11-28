#!/bin/bash
#SBATCH --job-name=anc_assoc
#SBATCH --partition=spill
#SBATCH --mem=64G
#SBATCH --time=3:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_04_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 04_assoc_by_cluster.R
