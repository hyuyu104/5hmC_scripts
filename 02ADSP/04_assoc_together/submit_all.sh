#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
mkdir -p logs

J1=$(sbatch --parsable slurm_01.sh)
echo "Submitted 01_assoc : job $J1"

J2=$(sbatch --parsable --dependency=afterok:$J1 slurm_02.sh)
echo "Submitted 02_plots : job $J2 (depends on $J1)"

echo ""
echo "Pipeline: $J1 → $J2"
echo "Logs: $(pwd)/logs/"
