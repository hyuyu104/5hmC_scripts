#!/usr/bin/env bash
#SBATCH --job-name=5hmC_overlap
#SBATCH --output=logs/01_%A_%a.out
#SBATCH --error=logs/01_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --array=1-22
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail
mkdir -p "${SLURM_SUBMIT_DIR}/logs"
cd "${SLURM_SUBMIT_DIR}"
module load r/4.5.0
module load bcftools/1.23.1
Rscript 01_check_overlap.R
