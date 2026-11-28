#!/bin/bash
#SBATCH --job-name=hmc_qtl
#SBATCH --output=logs/02_%A_%a.out
#SBATCH --error=logs/02_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --array=1-22

# Compute marginal cis-hmC-QTL summary statistics, one chromosome per array task.
# SAMPLE_SET defaults to ALL; pass MAP via:  sbatch --export=ALL,SAMPLE_SET=MAP slurm_02.sh
module load r/4.5.0
module load plink/1.90b6.21
cd <PROJECT_DIR>/04SummStats/01_qtl_sumstats
mkdir -p logs
export CHR=$SLURM_ARRAY_TASK_ID
export SAMPLE_SET=${SAMPLE_SET:-ALL}
Rscript 02_marginal_qtl.R
