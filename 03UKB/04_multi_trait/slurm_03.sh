#!/bin/bash
#SBATCH --job-name=mt_assoc
#SBATCH --partition=spill
#SBATCH --array=1-9
#SBATCH --mem=64G
#SBATCH --time=8:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_03_%A_%a.out

# one task per row of traits.tsv
mkdir -p logs
module load r/4.5.0
Rscript 03_assoc.R $SLURM_ARRAY_TASK_ID
