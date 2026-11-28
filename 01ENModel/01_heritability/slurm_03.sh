#!/bin/bash
#SBATCH --job-name=herit_chr_grm
#SBATCH --array=1-22
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/03_%A_%a.out
#SBATCH --error=logs/03_%A_%a.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail

mkdir -p logs
bash 03_make_chr_grm.sh
