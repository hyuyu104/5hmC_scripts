#!/bin/bash
#SBATCH --job-name=ad_gwas_overlap
#SBATCH --partition=spill
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=logs/run_%j.out
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
set -euo pipefail
cd <PROJECT_DIR>/scratch/03_ad_gwas_overlap
module load r/4.5.0
Rscript 01_prep.R
bash 02_ldsc.sh
module load r/4.5.0
Rscript 03_rg_summary.R
Rscript 04_snp_compare.R
echo "Done."
