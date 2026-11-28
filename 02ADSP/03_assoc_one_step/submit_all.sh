#!/usr/bin/env bash
# Steps 01 (white samples) and 02 (model prep) are independent — submit in parallel.
# Step 03 (array) waits for both; steps 04-06 chain sequentially after.
set -euo pipefail

cd "$(dirname "$0")"
mkdir -p logs

J1=$(sbatch --parsable slurm_01.sh)
echo "Submitted 01_white_samples : job $J1"

J2=$(sbatch --parsable slurm_02.sh)
echo "Submitted 02_prep_models   : job $J2"

J3=$(sbatch --parsable --dependency=afterok:$J1:$J2 slurm_03.sh)
echo "Submitted 03_predict_chr   : job $J3 (array, depends on $J1, $J2)"

J4=$(sbatch --parsable --dependency=afterok:$J3 slurm_04.sh)
echo "Submitted 04_combine_pred  : job $J4 (depends on $J3)"

J5=$(sbatch --parsable --dependency=afterok:$J4 slurm_05.sh)
echo "Submitted 05_assoc         : job $J5 (depends on $J4)"

J6=$(sbatch --parsable --dependency=afterok:$J5 slurm_06.sh)
echo "Submitted 06_check_output  : job $J6 (depends on $J5)"

echo ""
echo "Pipeline: ($J1 || $J2) → $J3 (array) → $J4 → $J5 → $J6"
echo "Logs: $(pwd)/logs/"
