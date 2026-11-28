#!/bin/bash
#SBATCH --job-name=ukb_liftmap
#SBATCH --partition=spill
#SBATCH --mem=16G
#SBATCH --time=1:00:00
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/slurm_01_%j.out

mkdir -p logs results

# Chain file: download on a login node beforehand if compute nodes lack internet.
CHAIN=results/hg38ToHg19.over.chain
if [ ! -f "$CHAIN" ]; then
  curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz \
    -o results/hg38ToHg19.over.chain.gz && gunzip -f results/hg38ToHg19.over.chain.gz
fi

module load r/4.5.0
Rscript 01_build_snp_map.R
