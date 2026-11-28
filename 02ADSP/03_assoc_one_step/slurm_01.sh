#!/usr/bin/env bash
#SBATCH --job-name=5hmC_white
#SBATCH --output=logs/01_%j.out
#SBATCH --error=logs/01_%j.err
#SBATCH --time=0:15:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail
mkdir -p "${SLURM_SUBMIT_DIR}/logs"
cd "${SLURM_SUBMIT_DIR}"
module load r/4.5.0
Rscript 01_white_samples.R
