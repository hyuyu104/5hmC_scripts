#!/bin/bash
# Chain-submit all steps with SLURM afterok dependencies.
# Run from the script directory on the HPC cluster.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"
mkdir -p logs

JID1=$(sbatch slurm_01.sh | awk '{print $NF}')
echo "Step 1 submitted: $JID1"

JID2=$(sbatch --dependency=afterok:"$JID1" slurm_02.sh | awk '{print $NF}')
echo "Step 2 submitted: $JID2 (depends on $JID1)"

JID3=$(sbatch --dependency=afterany:"$JID2" slurm_03.sh | awk '{print $NF}')
echo "Step 3 submitted: $JID3 (depends on $JID2)"

echo ""
echo "Monitor: squeue -u \$USER"
echo "Logs:    $SCRIPT_DIR/logs/"
