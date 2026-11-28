#!/bin/bash
#SBATCH --job-name=otters_tw
#SBATCH --output=logs/06_%A_%a.out
#SBATCH --error=logs/06_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --array=1-12
#
# TWAS over gwas x panel (6 GWAS x 2 panels = 12 tasks). A task is skipped when its GWAS
# is not harmonized yet or its omnibus_acat.tsv already exists (e.g. Bellenguez2022).
# After harmonization:  sbatch --dependency=afterok:<05_jobid> slurm_06.sh
cd <PROJECT_DIR>/04SummStats/06_twas
mkdir -p logs
GWAS_LIST=(Bellenguez2022 Wightman2021_noUKB Wightman2021 ADRD2026_all ADRD2026_noProxy AD2026_noBiobank)
PANELS=(rosmap 1kg_eur)
i=$((SLURM_ARRAY_TASK_ID-1))
nP=${#PANELS[@]}
g=$(( i / nP )); p=$(( i % nP ))
[ "$g" -ge ${#GWAS_LIST[@]} ] && exit 0
GWAS=${GWAS_LIST[$g]}; PANEL=${PANELS[$p]}
GF=<PROJECT_DIR>/04SummStats/05_gwas_harmonize/results/${GWAS}.zscore.txt
[ -f "$GF" ] || { echo "skip $GWAS (not harmonized yet)"; exit 0; }
[ -f "results/${GWAS}/${PANEL}/omnibus_acat.tsv" ] && { echo "skip $GWAS/$PANEL (done)"; exit 0; }
sh 01_test.sh "$GWAS" "$PANEL"
module load r/4.5.0
Rscript 02_acat_combine.R "$GWAS" "$PANEL"
