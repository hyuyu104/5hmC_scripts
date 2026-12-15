#!/bin/bash
#SBATCH --job-name=ukb4_pgen
#SBATCH --mem=96G
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/slurm_04_%j.out
#SBATCH --partition=spill
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
module load plink/2.00
Rscript 04_make_pgen.R
