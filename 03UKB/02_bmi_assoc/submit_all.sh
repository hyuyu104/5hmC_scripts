#!/bin/bash
# Submit the full UKB BMI association pipeline.
# Usage: sh submit_all.sh

mkdir -p logs

JID1=$(sbatch --parsable slurm_01.sh)
echo "Submitted 01_prep_models:  job $JID1"

JID2=$(sbatch --parsable --dependency=afterok:$JID1 slurm_02.sh)
echo "Submitted 02_predict_chr:  job $JID2 (depends on $JID1)"

JID3=$(sbatch --parsable --dependency=afterok:$JID2 slurm_03.sh)
echo "Submitted 03_combine_pred: job $JID3 (depends on $JID2)"

JID4=$(sbatch --parsable --dependency=afterok:$JID3 slurm_04.sh)
echo "Submitted 04_assoc:        job $JID4 (depends on $JID3)"

JID5=$(sbatch --parsable --dependency=afterok:$JID4 slurm_05.sh)
echo "Submitted 05_plots:        job $JID5 (depends on $JID4)"
