#!/bin/bash
#SBATCH --job-name=herit_local_all
#SBATCH --time=01:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/06_all_%A_%a.out
#SBATCH --error=logs/06_all_%A_%a.err
#SBATCH --mail-user=<EMAIL>
#SBATCH --mail-type=FAIL

# Array size and OFFSET are set at submission time by submit_all_peaks.sh.

set -euo pipefail

mkdir -p logs
bash 06_herit_local_all.sh
