#!/usr/bin/env bash
# Submit all 04_verify_assoc steps as a dependent chain.
# Run from the 04_verify_assoc directory on the HPC cluster:
#   sh submit_all.sh
set -euo pipefail
cd "<PROJECT_DIR>/01ENModel/04_verify_assoc"
mkdir -p logs

JOB1=$(sbatch --parsable slurm_01.sh)
echo "01_build_inputs    : job $JOB1"

JOB2=$(sbatch --parsable --dependency=afterok:$JOB1 slurm_02.sh)
echo "02_predict (array) : job $JOB2"

JOB3=$(sbatch --parsable --dependency=afterok:$JOB2 slurm_03.sh)
echo "03_associate       : job $JOB3"

JOB4=$(sbatch --parsable --dependency=afterok:$JOB3 slurm_04.sh)
echo "04_meta_compare    : job $JOB4"

echo "All jobs submitted. Email will be sent on completion or failure."
