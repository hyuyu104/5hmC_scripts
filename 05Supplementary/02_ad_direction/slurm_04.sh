#!/bin/bash
#SBATCH --job-name=adsp_ss
#SBATCH --partition=spill
#SBATCH --array=1-22
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/04_%A_%a.out
#SBATCH --error=logs/04_%A_%a.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
module load r/4.5.0
module load plink/1.90b6.21          # plink (LD extraction); plink2 called by full path in the R script
module load bcftools/1.23.1
cd <PROJECT_DIR>/scratch/02_ad_direction
Rscript 04_adsp_sumstats_chr.R
