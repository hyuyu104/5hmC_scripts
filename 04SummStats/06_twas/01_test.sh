#!/bin/bash
# OTTERS Stage-II TWAS for one GWAS x LD panel, all five testing-stage models.
# Usage: sh 01_test.sh <gwas_name> <panel>      panel = rosmap | 1kg_eur
# Reads weights from 03_train_otters/results/<panel>/chr<N>, GWAS from 05_gwas_harmonize.
set -euo pipefail
GWAS="$1"; PANEL="$2"
source <PROJECT_DIR>/04SummStats/00_setup/env.sh
ROOT=$OTTERS_ROOT
ANNO=$ROOT/01_qtl_sumstats/results/exp_anno_selected.txt   # trained (heritable) peaks
GWASF=$ROOT/05_gwas_harmonize/results/${GWAS}.zscore.txt
[ -f "$GWASF" ] || { echo "missing gwas: $GWASF"; exit 1; }

WORK=<SCRATCH_DIR>/04SummStats/06_twas/${GWAS}/${PANEL}
mkdir -p "$WORK"
ln -sfn <SCRATCH_DIR>/04SummStats/06_twas "$ROOT/06_twas/results"

for chr in $(seq 1 22); do
  WDIR=$ROOT/03_train_otters/results/$PANEL/chr${chr}
  [ -d "$WDIR" ] || { echo "skip chr${chr} (no weights)"; continue; }
  case "$PANEL" in
    rosmap)  GENO=$ROOT/02_ld_reference/results/rosmap ;;
    1kg_eur) GENO=$ROOT/02_ld_reference/results/1kg_eur/chr${chr} ;;
  esac
  python3 "$OTTERS_DIR/testing.py" \
    --OTTERS_dir="$OTTERS_DIR" \
    --weight_dir="$WDIR" \
    --models=P0.001,P0.05,lassosum,SDPR,PRScs \
    --anno_dir="$ANNO" \
    --geno_dir="$GENO" \
    --out_dir="$WORK/chr${chr}" \
    --gwas_file="$GWASF" \
    --chrom="$chr" \
    --thread=1
done
echo "TWAS done: gwas=$GWAS panel=$PANEL -> $WORK"
