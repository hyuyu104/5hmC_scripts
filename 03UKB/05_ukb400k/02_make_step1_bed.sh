#!/bin/bash
#SBATCH --job-name=ukb4_bed
#SBATCH --partition=spill
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
#SBATCH --output=logs/slurm_02_%j.out
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=<EMAIL>
# Genotyped (array) SNP set for REGENIE step 1, restricted to the analysis sample.
# Variant list = the 174,957 LD-pruned (r2 < 0.1), MAF > 0.01 array SNPs used by
# Rowland et al. 2022 for their REGENIE null model (same lab pipeline).
set -euo pipefail
mkdir -p logs
module load plink/1.90b6.21

WKDIR=<PROJECT_DIR>
OUT=$WKDIR/03UKB/05_ukb400k/results/step1_geno
G=<UKB_CALLS_DIR>
FAM=<UKB_PHENO_DIR>/fam_files_new
PRUNED_BIM=<UKB_PRUNED_DIR>/ukb_allChrs_LD_pruned_MAF0.01.bim
KEEP=$WKDIR/03UKB/05_ukb400k/results/regenie_keep.txt
mkdir -p $OUT

if [ -f $OUT/ukb_step1.bed ]; then echo "exists - skipping"; exit 0; fi
cut -f2 $PRUNED_BIM > $OUT/pruned_snps.txt
rm -f $OUT/merge_list.txt
for chr in $(seq 1 22); do
  plink --bed $G/calls_bed/ukb_cal_chr${chr}_v2.bed \
        --bim $G/calls_bim/ukb_snp_chr${chr}_v2.bim \
        --fam $FAM/ukb<UKB_APP_ID>_cal_chr${chr}_v2_s<UKB_FAM_N>.fam \
        --extract $OUT/pruned_snps.txt --keep $KEEP \
        --make-bed --threads 4 --memory 40000 --out $OUT/chr${chr} > /dev/null
  [ $chr -gt 1 ] && echo "$OUT/chr${chr}" >> $OUT/merge_list.txt
  echo "chr$chr: $(wc -l < $OUT/chr${chr}.bim) SNPs"
done
plink --bfile $OUT/chr1 --merge-list $OUT/merge_list.txt --maf 0.01 \
      --make-bed --threads 4 --memory 40000 --out $OUT/ukb_step1
rm -f $OUT/chr*.bed $OUT/chr*.bim $OUT/chr*.fam $OUT/chr*.log $OUT/chr*.nosex
echo "step-1 set: $(wc -l < $OUT/ukb_step1.bim) SNPs x $(wc -l < $OUT/ukb_step1.fam) samples"
