#!/usr/bin/env bash
#SBATCH --job-name=va04_meta
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/04_meta_%j.out
#SBATCH --error=logs/04_meta_%j.err
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
Rscript 04_meta_compare.R
