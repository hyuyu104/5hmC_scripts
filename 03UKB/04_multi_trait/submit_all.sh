#!/bin/bash
# Run the full multi-trait pipeline. Usage (from this folder, on the LOGIN node):
#   sh submit_all.sh
# 02 needs internet, so it runs here on the login node; the rest are SLURM jobs.

mkdir -p logs
module load r/4.5.0
Rscript 02_download_gwas.R || { echo "GWAS download failed"; exit 1; }

JID1=$(sbatch --parsable slurm_01.sh)
echo "Submitted 01_build_phenos: job $JID1"
JID3=$(sbatch --parsable --dependency=afterok:$JID1 slurm_03.sh)
echo "Submitted 03_assoc array:  job $JID3 (depends on $JID1)"
JID4=$(sbatch --parsable --dependency=afterok:$JID3 slurm_04.sh)
echo "Submitted 04+05 summary:   job $JID4 (depends on $JID3)"
