#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "${SCRIPT_DIR}"

J0=$(sbatch --parsable slurm_00.sh)
echo "Submitted 00_white_samples:   job ${J0}"

J1=$(sbatch --parsable --dependency=afterok:${J0} slurm_01.sh)
echo "Submitted 01_check_overlap:   job ${J1} (array, after ${J0})"

J1b=$(sbatch --parsable --dependency=afterok:${J1} slurm_01b.sh)
echo "Submitted 01b_combine_overlap: job ${J1b} (after ${J1})"

J2=$(sbatch --parsable --dependency=afterok:${J1b} slurm_02.sh)
echo "Submitted 02_summarize:       job ${J2} (after ${J1b})"

J3=$(sbatch --parsable --dependency=afterok:${J2} slurm_03.sh)
echo "Submitted 03_check_orient:    job ${J3} (after ${J2})"

J4=$(sbatch --parsable --dependency=afterok:${J3} slurm_04.sh)
echo "Submitted 04_extract_dosage:  job ${J4} (after ${J3})"

echo ""
echo "Pipeline: ${J0} → ${J1} → ${J1b} → ${J2} → ${J3} → ${J4}"
echo "Logs: ${SCRIPT_DIR}/logs/"
