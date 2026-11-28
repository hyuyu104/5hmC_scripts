#!/bin/bash
#SBATCH --job-name=5hmC_pheno
#SBATCH --output=logs/01_%j.out
#SBATCH --error=logs/01_%j.err
#SBATCH --time=4:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --partition=general

module load r/4.5.0

cd <PROJECT_DIR>/01ENModel/02b_EN_ROSMAP
Rscript 01_prepare_pheno.R
