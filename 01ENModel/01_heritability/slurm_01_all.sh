#!/bin/bash
#SBATCH --job-name=herit_pheno_all
#SBATCH --time=04:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/01_all_%j.out
#SBATCH --error=logs/01_all_%j.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail

mkdir -p logs
module load r/4.4.0

Rscript 01_prepare_pheno_all.R
