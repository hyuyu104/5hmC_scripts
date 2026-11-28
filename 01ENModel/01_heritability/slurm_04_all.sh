#!/bin/bash
#SBATCH --job-name=herit_genome_all
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/04_all_%A_%a.out
#SBATCH --error=logs/04_all_%A_%a.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

# Array size and OFFSET are set at submission time by submit_all_peaks.sh.

set -euo pipefail

mkdir -p logs
bash 04_herit_genome_all.sh
