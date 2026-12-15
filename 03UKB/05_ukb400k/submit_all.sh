#!/bin/bash
# Full UKB ~400k re-analysis. Usage (from this folder on the HPC cluster): sh submit_all.sh
#   01 sample/covariates/phenotypes -> 02 step-1 genotype set  -> 05 REGENIE step 1 (qt, bt)
#                                   -> 03 prediction (chr 1-22) -> 04 pgen
#   04 + 05 -> 06 REGENIE step 2 -> 07 summary + 08 GWAS enrichment + 09 BMI relevance
set -euo pipefail
mkdir -p logs
J1=$(sbatch --parsable slurm_01.sh);                                  echo "01 sample:   $J1"
J2=$(sbatch --parsable --dependency=afterok:$J1 02_make_step1_bed.sh); echo "02 bed:      $J2"
J3=$(sbatch --parsable --dependency=afterok:$J1 slurm_03.sh);          echo "03 predict:  $J3"
J4=$(sbatch --parsable --dependency=afterok:$J3 slurm_04.sh);          echo "04 pgen:     $J4"
J5=$(sbatch --parsable --dependency=afterok:$J2 05_regenie_step1.sh);  echo "05 step1:    $J5"
# step 2 per trait type, each as soon as its own step 1 task is done
J6a=$(sbatch --parsable --array=1 --dependency=afterok:$J4:${J5}_1 06_regenie_step2.sh); echo "06 step2 qt: $J6a"
J6b=$(sbatch --parsable --array=2 --dependency=afterok:$J4:${J5}_2 06_regenie_step2.sh); echo "06 step2 bt: $J6b"
J7=$(sbatch --parsable --dependency=afterok:$J6a:$J6b slurm_07.sh);    echo "07-09 summary: $J7"
