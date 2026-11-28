#!/bin/bash
#SBATCH --job-name=mt_phenos
#SBATCH --partition=spill
#SBATCH --mem=48G
#SBATCH --time=2:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_01_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 01_build_phenos.R
