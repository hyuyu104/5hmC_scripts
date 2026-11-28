#!/bin/bash
#SBATCH --job-name=ukb_gc
#SBATCH --partition=spill
#SBATCH --mem=8G
#SBATCH --time=0:20:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_07_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 07_gc_correction.R
