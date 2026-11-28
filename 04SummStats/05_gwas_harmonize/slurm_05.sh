#!/bin/bash
#SBATCH --job-name=gwas_harm
#SBATCH --output=logs/05_%A_%a.out
#SBATCH --error=logs/05_%A_%a.err
#SBATCH --time=4:00:00
#SBATCH --mem=48G
#SBATCH --cpus-per-task=2
#SBATCH --partition=spill
#SBATCH --array=1-5
#
# Harmonize the staged GWAS listed in GWAS_LIST (raw path + build from config_gwas.tsv),
# then run the format/lambda check. Bellenguez2022 was harmonized earlier (hm_* branch).
#   sbatch slurm_05.sh
cd <PROJECT_DIR>/04SummStats/05_gwas_harmonize
mkdir -p logs results
GWAS_LIST=(Wightman2021_noUKB Wightman2021 ADRD2026_all ADRD2026_noProxy AD2026_noBiobank)
GWAS=${GWAS_LIST[$((SLURM_ARRAY_TASK_ID-1))]}
[ -n "$GWAS" ] || exit 0

# hg19->hg38 chain for rtracklayer (Wightman2021* are GRCh37); stage once, race-safe.
CHAIN=hg19ToHg38.over.chain
if [ ! -f "$CHAIN" ]; then
  TMP=$(mktemp -p . chain.XXXX)
  wget -q -O - https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz | gunzip -c > "$TMP"
  [ -f "$CHAIN" ] && rm -f "$TMP" || mv "$TMP" "$CHAIN"
fi

module load r/4.5.0
Rscript 02_harmonize_gwas.R "$GWAS"
Rscript 03_check_gwas.R "results/${GWAS}.zscore.txt"
