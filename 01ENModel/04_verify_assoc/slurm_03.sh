#!/usr/bin/env bash
#SBATCH --job-name=va03_assoc
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --array=1-10
#SBATCH --output=logs/03_assoc_%a_%j.out
#SBATCH --error=logs/03_assoc_%a_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
Rscript 03_associate.R
