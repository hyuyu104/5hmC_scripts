#!/bin/bash
#SBATCH --job-name=herit_genome_grm
#SBATCH --time=08:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8
#SBATCH --output=logs/02_%j.out
#SBATCH --error=logs/02_%j.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

set -euo pipefail

mkdir -p logs
bash 02_make_genome_grm.sh
