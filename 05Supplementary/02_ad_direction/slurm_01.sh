#!/bin/bash
#SBATCH --job-name=ad_dir_diag
#SBATCH --partition=spill
#SBATCH --array=1-22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --output=logs/01_%A_%a.out
#SBATCH --error=logs/01_%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
module load r/4.5.0
module load plink/1.90b6.21
module load bcftools/1.23.1
cd <PROJECT_DIR>/scratch/02_ad_direction
Rscript 01_diag_chr.R
