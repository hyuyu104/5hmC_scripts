#!/bin/bash
#SBATCH --job-name=anc_predict
#SBATCH --partition=spill
#SBATCH --array=1-22
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_02_%A_%a.out

mkdir -p logs
module load r/4.5.0
module load plink/2.00
Rscript 02_predict_nonwhite_chr.R
