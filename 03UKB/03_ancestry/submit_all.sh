#!/bin/bash
# Submit the full UKB ancestry analysis pipeline.
# Usage: sh submit_all.sh
#
# Reuses 02_bmi_assoc outputs (models_norms.rds, European predicted_5hmc.rds),
# so 02_bmi_assoc must have completed first.

mkdir -p logs

JID1=$(sbatch --parsable slurm_01.sh)
echo "Submitted 01_prepare_ancestry:        job $JID1"

JID2=$(sbatch --parsable --dependency=afterok:$JID1 slurm_02.sh)
echo "Submitted 02_predict_nonwhite (array): job $JID2 (depends on $JID1)"

JID3=$(sbatch --parsable --dependency=afterok:$JID2 slurm_03.sh)
echo "Submitted 03_combine_pred:            job $JID3 (depends on $JID2)"

JID4=$(sbatch --parsable --dependency=afterok:$JID3 slurm_04.sh)
echo "Submitted 04_assoc_by_cluster:        job $JID4 (depends on $JID3)"

JID5=$(sbatch --parsable --dependency=afterok:$JID3 slurm_05.sh)
echo "Submitted 05_continuous_ancestry:     job $JID5 (depends on $JID3)"

JID6=$(sbatch --parsable --dependency=afterok:$JID4:$JID5 slurm_06.sh)
echo "Submitted 06_plots:                   job $JID6 (depends on $JID4,$JID5)"
