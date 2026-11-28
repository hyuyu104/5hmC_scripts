#!/usr/bin/env bash
# Run 01 -> 02 -> 03 as one SLURM job (each step is minutes). Usage: sh submit_all.sh
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p logs
sbatch --job-name=5hmC_exclros --partition=spill --time=4:00:00 --mem=48G --cpus-per-task=1 \
  --output=logs/run_%j.out --error=logs/run_%j.err \
  --mail-user=<EMAIL> --mail-type=FAIL \
  --wrap="module load r/4.5.0 && Rscript 01_identity_check.R && Rscript 02_assoc_exclude.R && Rscript 03_compare.R"
