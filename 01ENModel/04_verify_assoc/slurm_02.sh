#!/usr/bin/env bash
#SBATCH --job-name=va02_predict
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --array=1-22
#SBATCH --output=logs/02_predict_%a_%j.out
#SBATCH --error=logs/02_predict_%a_%j.err
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
module load plink/1.90b6.21
Rscript 02_predict.R
