#!/bin/bash
#SBATCH --job-name=results
#SBATCH --output=logs/res_%j.out
#SBATCH --error=logs/res_%j.err
#SBATCH --time=1:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#
# Collate TWAS omnibus results + Manhattan/QQ/lambda_GC. Submit after TWAS:
#   sbatch --dependency=afterok:<twas_jobid> slurm_results.sh
module load r/4.5.0
cd <PROJECT_DIR>/04SummStats/07_results
mkdir -p logs
Rscript 01_significant_peaks.R
Rscript 02_plots.R
Rscript 03_cross_gwas.R
Rscript 04_direction.R rosmap
echo RESULTS_DONE
