#!/bin/bash
#SBATCH --job-name=ukb4_summary
#SBATCH --partition=spill
#SBATCH --mem=128G
#SBATCH --time=6:00:00
#SBATCH --cpus-per-task=2
#SBATCH --output=logs/slurm_07_%j.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
mkdir -p logs
module load r/4.5.0
Rscript 07_summary.R
Rscript 08_gwas_enrichment.R
Rscript 09_bmi_relevance.R
