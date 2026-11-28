#!/bin/bash
# End-to-end smoke test of the OTTERS toolchain on its bundled Example (chr 4).
# Confirms training.py (all 4 methods incl. SDPR + lassosum) and testing.py run.
#   sh 02_smoke_test.sh
set -euo pipefail
source <PROJECT_DIR>/04SummStats/00_setup/env.sh

cd "$OTTERS_DIR/Example"
rm -rf smoke_Results smoke_TWAS

python3 "$OTTERS_DIR/training.py" \
  --OTTERS_dir="$OTTERS_DIR" \
  --SDPR_dir="$SDPR_DIR" \
  --anno_dir=exp_anno.txt \
  --geno_dir=Exp_geno \
  --sst_file=Exp_eQTLSumStats.txt \
  --out_dir=smoke_Results \
  --chrom=4 \
  --r2=0.99 \
  --models=PT,lassosum,SDPR,PRScs \
  --lassosum_ld_blocks=EUR.hg38 \
  --thread=1

python3 "$OTTERS_DIR/testing.py" \
  --OTTERS_dir="$OTTERS_DIR" \
  --weight_dir="$OTTERS_DIR/Example/smoke_Results" \
  --models=P0.001,P0.05,lassosum,SDPR,PRScs \
  --anno_dir=exp_anno.txt \
  --geno_dir=Exp_geno \
  --out_dir=smoke_TWAS \
  --gwas_file=Exp_GWASSumStats.txt \
  --chrom=4 \
  --thread=1

echo "=== training weight outputs ==="; ls -R smoke_Results | head -30
echo "=== TWAS outputs ==="; ls -R smoke_TWAS; echo "--- head ---"; find smoke_TWAS -name '*.txt' | head -1 | xargs head -3
echo "SMOKE TEST PASSED"
