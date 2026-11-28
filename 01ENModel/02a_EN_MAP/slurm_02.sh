#!/bin/bash
#SBATCH --job-name=5hmC_en_r
#SBATCH --output=logs/02_%A_%a.out
#SBATCH --error=logs/02_%A_%a.err
#SBATCH --time=4:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --partition=general
#SBATCH --array=1-2000   # ceiling(189308/100)=1894; 2000 is a safe upper bound

module load r/4.5.0
module load plink/1.90b6.21

cd <PROJECT_DIR>/01ENModel/02a_EN_MAP
Rscript 02_fit_en.R
