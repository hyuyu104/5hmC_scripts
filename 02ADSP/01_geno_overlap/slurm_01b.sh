#!/usr/bin/env bash
#SBATCH --job-name=5hmC_combine
#SBATCH --output=logs/01b_%j.out
#SBATCH --error=logs/01b_%j.err
#SBATCH --time=0:15:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail
mkdir -p "${SLURM_SUBMIT_DIR}/logs"
cd "${SLURM_SUBMIT_DIR}"
module load r/4.5.0
Rscript 01b_combine_overlap.R
