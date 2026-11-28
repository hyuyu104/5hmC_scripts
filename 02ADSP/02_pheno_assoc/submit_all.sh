#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "${SCRIPT_DIR}"

# Optional: sh submit_all.sh <upstream_job_id>
AFTER=${1:-}
DEP_ARG=${AFTER:+--dependency=afterok:${AFTER}}

J1=$(sbatch --parsable ${DEP_ARG} slurm_01.sh)
echo "Submitted 01_predict: job ${J1}${AFTER:+ (after ${AFTER})}"

J2=$(sbatch --parsable --dependency=afterok:${J1} slurm_02.sh)
echo "Submitted 02_assoc:   job ${J2} (after ${J1})"

J3=$(sbatch --parsable --dependency=afterok:${J2} slurm_03.sh)
echo "Submitted 03_plots:   job ${J3} (after ${J2})"

echo ""
echo "Pipeline: ${J1} → ${J2} → ${J3}"
echo "Logs: ${SCRIPT_DIR}/logs/"
