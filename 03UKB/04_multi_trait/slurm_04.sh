#!/bin/bash
#SBATCH --job-name=mt_summary
#SBATCH --partition=spill
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_04_%j.out

mkdir -p logs
module load r/4.5.0
Rscript 04_summary.R && Rscript 05_gwas_enrichment.R
