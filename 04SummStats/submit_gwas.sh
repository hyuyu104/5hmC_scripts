#!/bin/bash
# Submit the GWAS -> 5hmC-wide association chain with dependencies:
#   05 harmonize (array) -> 06 OTTERS TWAS + ACAT-O (array; done tasks skipped) -> 07 results
# Run on the HPC cluster from 04SummStats/:  sh submit_gwas.sh
# Edit GWAS_LIST in 05_gwas_harmonize/slurm_05.sh and 06_twas/slurm_06.sh for new GWAS.
set -euo pipefail
ROOT=<PROJECT_DIR>/04SummStats
j5=$(cd $ROOT/05_gwas_harmonize && sbatch --parsable slurm_05.sh)
j6=$(cd $ROOT/06_twas && sbatch --parsable --dependency=afterok:$j5 slurm_06.sh)
j7=$(cd $ROOT/07_results && sbatch --parsable --dependency=afterok:$j6 slurm_results.sh)
echo "05 harmonize=$j5  06 twas=$j6  07 results=$j7"
