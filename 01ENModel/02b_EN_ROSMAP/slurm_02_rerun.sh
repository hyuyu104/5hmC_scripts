#!/bin/bash
#SBATCH --job-name=5hmC_en_rerun
#SBATCH --output=logs/02r_%A_%a.out
#SBATCH --error=logs/02r_%A_%a.err
#SBATCH --time=4:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --array=17,32-35,42-90,92-130,132-202

module load r/4.5.0
module load plink/1.90b6.21

cd <PROJECT_DIR>/01ENModel/02b_EN_ROSMAP
Rscript 02_fit_en.R
