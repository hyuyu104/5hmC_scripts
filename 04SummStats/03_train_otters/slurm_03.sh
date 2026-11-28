#!/bin/bash
#SBATCH --job-name=otters_tr
#SBATCH --output=logs/03_%A_%a.out
#SBATCH --error=logs/03_%A_%a.err
#SBATCH --time=4-00:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --array=1-44
#
# Train OTTERS weights over panel x chromosome.
# Tasks  1-22 -> rosmap chr1..22 ; tasks 23-44 -> 1kg_eur chr1..22.
# Pass SST_SET=MAP via --export=ALL,SST_SET=MAP to train the MAP-only benchmark weights.
cd <PROJECT_DIR>/04SummStats/03_train_otters
mkdir -p logs
T=$SLURM_ARRAY_TASK_ID
if [ "$T" -le 22 ]; then PANEL=rosmap;  CHR=$T;        else PANEL=1kg_eur; CHR=$((T-22)); fi
sh 01_train.sh "$PANEL" "$CHR"
