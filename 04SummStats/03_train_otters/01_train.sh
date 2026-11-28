#!/bin/bash
# Train OTTERS eQTL(5hmC) weights for one LD panel + one chromosome, all four methods.
# Usage: sh 01_train.sh <panel> <chr>          panel = rosmap | 1kg_eur
# Optional env SST_SET (ALL default | MAP) selects the sst sample set (for the benchmark).
set -euo pipefail
PANEL="$1"; CHR="$2"
SST_SET=${SST_SET:-ALL}
source <PROJECT_DIR>/04SummStats/00_setup/env.sh

ROOT=$OTTERS_ROOT
SST=$ROOT/01_qtl_sumstats/results/$SST_SET/sst_chr${CHR}.txt
ANNO=$ROOT/01_qtl_sumstats/results/exp_anno_selected.txt   # 2,059 02b-heritable peaks
case "$PANEL" in
  rosmap)  GENO=$ROOT/02_ld_reference/results/rosmap_chr/chr${CHR} ;; # per-chr bfile
  1kg_eur) GENO=$ROOT/02_ld_reference/results/1kg_eur/chr${CHR} ;;    # per-chr bfile
  *) echo "unknown panel: $PANEL"; exit 1 ;;
esac
[ -f "$SST" ] || { echo "missing sst: $SST"; exit 1; }

# Route bulky weight output to /work; expose under results/ via symlink.
SUB=$( [ "$SST_SET" = MAP ] && echo results_MAP || echo results )
WORK=<SCRATCH_DIR>/04SummStats/03_train_otters/$SUB/$PANEL
mkdir -p "$WORK"
ln -sfn "<SCRATCH_DIR>/04SummStats/03_train_otters/$SUB" "$ROOT/03_train_otters/$SUB"

python3 "$OTTERS_DIR/training.py" \
  --OTTERS_dir="$OTTERS_DIR" \
  --SDPR_dir="$SDPR_DIR" \
  --anno_dir="$ANNO" \
  --geno_dir="$GENO" \
  --sst_file="$SST" \
  --out_dir="$WORK/chr${CHR}" \
  --chrom="$CHR" \
  --r2=0.99 \
  --models=PT,lassosum,SDPR,PRScs \
  --lassosum_ld_blocks=EUR.hg38 \
  --thread=1
echo "trained panel=$PANEL chr=$CHR set=$SST_SET -> $WORK/chr${CHR}"
