#!/bin/bash
#SBATCH --job-name=global5hmc
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
#SBATCH --output=logs/run_%j.out
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
module load r/4.5.0
BASE=<PROJECT_DIR>/scratch/01_global_5hmC
cd "$BASE"
Rscript 01_global_metrics_rosmap.R
Rscript 02_global_metrics_adsp.R
Rscript 03_compare_groups.R
Rscript 04_plots.R
echo "Done."
