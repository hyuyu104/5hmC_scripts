#!/bin/bash
#SBATCH --job-name=otters_smoke
#SBATCH --output=logs/smoke_%j.out
#SBATCH --error=logs/smoke_%j.err
#SBATCH --time=0:30:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#
# Compute-node smoke: train all 4 methods on 3 real chr22 peaks using the per-chr ROSMAP
# panel, to validate timing/correctness before the full array. (Login nodes kill the
# SDPR/PRS-CS MCMC, so this MUST run via SLURM.)
set -euo pipefail
source <PROJECT_DIR>/04SummStats/00_setup/env.sh
ROOT=$OTTERS_ROOT
SM=<SCRATCH_DIR>/04SummStats/_smoke_train
mkdir -p "$SM"; cd "$SM"
head -1 "$ROOT/01_qtl_sumstats/results/exp_anno.txt" > anno.txt
grep -E "C22P107557|C22P107558|C22P107559" "$ROOT/01_qtl_sumstats/results/exp_anno.txt" >> anno.txt
head -1 "$ROOT/01_qtl_sumstats/results/ALL/sst_chr22.txt" > sst.txt
grep -E "C22P107557|C22P107558|C22P107559" "$ROOT/01_qtl_sumstats/results/ALL/sst_chr22.txt" >> sst.txt

rm -rf "$SM/out"
/usr/bin/time -v python3 "$OTTERS_DIR/training.py" \
  --OTTERS_dir="$OTTERS_DIR" --SDPR_dir="$SDPR_DIR" \
  --anno_dir=anno.txt --geno_dir="$ROOT/02_ld_reference/results/rosmap_chr/chr22" \
  --sst_file=sst.txt --out_dir="$SM/out" --chrom=22 --r2=0.99 \
  --models=PT,lassosum,SDPR,PRScs --lassosum_ld_blocks=EUR.hg38 --thread=1 2>&1 | tail -20
echo "=== weight line counts ==="
for m in P0.001 P0.05 lassosum SDPR PRScs; do echo -n "$m: "; wc -l < "$SM/out/$m.txt"; done
echo "SMOKE_DONE"
