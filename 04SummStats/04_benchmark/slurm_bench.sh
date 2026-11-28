#!/bin/bash
#SBATCH --job-name=bench
#SBATCH --output=logs/bench_%j.out
#SBATCH --error=logs/bench_%j.err
#SBATCH --time=4:00:00
#SBATCH --mem=24G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#
# Benchmark stage: imputation R2 for both panels + EN concordance + peak selection.
# Submit with a dependency on the training (or chr20 rerun) so 1kg weights are complete:
#   sbatch --dependency=afterok:<jobid> slurm_bench.sh
module load r/4.5.0
module load plink/1.90b6.21
cd <PROJECT_DIR>/04SummStats/04_benchmark
mkdir -p logs
Rscript 01_impute_r2.R rosmap
Rscript 01_impute_r2.R 1kg_eur
Rscript 02_concordance.R
Rscript 04_select_peaks.R
echo BENCH_DONE
