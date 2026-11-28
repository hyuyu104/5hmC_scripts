#!/bin/bash
#SBATCH --job-name=adsp_ind_logit
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --output=logs/05_%j.out
#SBATCH --error=logs/05_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
# 05 (individual-level logistic) then 06 (compare). Submit with --dependency=afterok:<04 array job>.
set -euo pipefail
module load r/4.5.0
cd <PROJECT_DIR>/scratch/02_ad_direction
Rscript 05_indiv_logistic.R
Rscript 06_compare_adsp.R
