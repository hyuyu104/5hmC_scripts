#!/usr/bin/env bash
#SBATCH --job-name=va01_build
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/01_build_%j.out
#SBATCH --error=logs/01_build_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
Rscript 01_build_inputs.R
