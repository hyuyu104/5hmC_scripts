#!/usr/bin/env bash
#SBATCH --job-name=5hmC_plots_tog
#SBATCH --output=logs/02_%j.out
#SBATCH --error=logs/02_%j.err
#SBATCH --time=30:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL,END

set -euo pipefail
mkdir -p "${SLURM_SUBMIT_DIR}/logs"
cd "${SLURM_SUBMIT_DIR}"
module load r/4.5.0
Rscript 02_plots.R
