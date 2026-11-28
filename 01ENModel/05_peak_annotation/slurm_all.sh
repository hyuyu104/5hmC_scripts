#!/bin/bash
#SBATCH --job-name=5hmC_peakanno
#SBATCH --output=logs/anno_%j.out
#SBATCH --error=logs/anno_%j.err
#SBATCH --time=6:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
# Run steps 01–04 in one job. Reference files must already exist:
#   sh 00_download_refs.sh    (login node, needs internet)
#   mkdir -p logs && sbatch slurm_all.sh
set -euo pipefail
module load r/4.5.0

cd <PROJECT_DIR>/01ENModel/05_peak_annotation
Rscript 01_peak_features.R
Rscript 02_annotate.R
Rscript 03_enrichment.R
Rscript 04_plots.R
