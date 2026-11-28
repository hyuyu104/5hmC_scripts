#!/usr/bin/env bash
#SBATCH --job-name=5hmC_orient
#SBATCH --output=logs/03_%j.out
#SBATCH --error=logs/03_%j.err
#SBATCH --time=0:20:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail
mkdir -p "${SLURM_SUBMIT_DIR}/logs"
cd "${SLURM_SUBMIT_DIR}"
module load r/4.5.0
Rscript 03_check_orientation.R
