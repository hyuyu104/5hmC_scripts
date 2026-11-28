#!/bin/bash
#SBATCH --job-name=meta_analysis
#SBATCH --partition=spill
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=logs/meta_%j.out
#SBATCH --error=logs/meta_%j.err

set -euo pipefail

SCRIPT_DIR="<PROJECT_DIR>/02ADSP/05_meta_analysis"
cd "$SCRIPT_DIR"
mkdir -p logs

module load r/4.5.0

echo "[$(date)] Running 01_meta_analysis.R"
Rscript 01_meta_analysis.R

echo "[$(date)] Running 02_plots.R"
Rscript 02_plots.R

echo "[$(date)] Done."
