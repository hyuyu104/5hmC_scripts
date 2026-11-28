#!/bin/bash
#SBATCH --job-name=5hmC_combine
#SBATCH --output=logs/03_%j.out
#SBATCH --error=logs/03_%j.err
#SBATCH --time=2:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=2
#SBATCH --partition=general

module load r/4.5.0

cd <PROJECT_DIR>/01ENModel/02b_EN_ROSMAP
Rscript 03_combine.R
