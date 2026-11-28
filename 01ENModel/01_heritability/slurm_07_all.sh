#!/bin/bash
#SBATCH --job-name=herit_combine_all
#SBATCH --time=02:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/07_all_%j.out
#SBATCH --error=logs/07_all_%j.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL,END

set -euo pipefail

mkdir -p logs
module load r/4.4.0

Rscript 07_combine_all.R
