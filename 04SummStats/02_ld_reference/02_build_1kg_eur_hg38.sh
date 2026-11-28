#!/bin/bash
#SBATCH --job-name=1kg_eur
#SBATCH --output=logs/1kg_%A_%a.out
#SBATCH --error=logs/1kg_%A_%a.err
#SBATCH --time=8:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --partition=spill
#SBATCH --array=1-22
#
# Build a 1000G EUR hg38 LD panel (per chromosome) from the NYGC high-coverage release,
# matching the ROSMAP panel conventions: numeric chromosomes and CHR:POS variant IDs.
# Output: per-chr PLINK bfiles results/1kg_eur/chr<N>.{bed,bim,fam} (routed to /work).
set -euo pipefail
module load bcftools/1.23.1
module load plink/1.90b6.21

chr=${SLURM_ARRAY_TASK_ID:-${1:?pass chr}}
HC=<KG_DIR>/high-coverage/orig
EUR=<KG_DIR>/phase_3/ID/EUR.IDs       # 503 EUR sample IDs
W=<SCRATCH_DIR>/04SummStats/02_ld_reference/1kg_eur
PROJ=<PROJECT_DIR>/04SummStats/02_ld_reference/results
mkdir -p "$W" "$PROJ"
ln -sfn "$W" "$PROJ/1kg_eur"                                # expose /work dir under results/

vcf=$HC/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chr${chr}.recalibrated_variants.vcf.gz
map=$W/rename_chr${chr}.txt
printf 'chr%s\t%s\n' "$chr" "$chr" > "$map"                 # strip "chr" -> numeric

# Subset to EUR, biallelic SNPs, drop monomorphic, rename chrom -> numeric, ID -> CHR:POS
bcftools view -S "$EUR" --force-samples -m2 -M2 -v snps "$vcf" -Ou \
  | bcftools view -e 'AC==0 || AC==AN' -Ou \
  | bcftools annotate --rename-chrs "$map" --set-id '%CHROM:%POS' -Oz -o "$W/tmp_chr${chr}.vcf.gz"

# MAF>=0.01 within EUR; numeric chrom output
plink --vcf "$W/tmp_chr${chr}.vcf.gz" --maf 0.01 --snps-only --double-id \
      --output-chr 26 --make-bed --out "$W/chr${chr}" --silent
rm -f "$W/tmp_chr${chr}.vcf.gz" "$map"
echo "1kg_eur chr${chr}: $(wc -l < "$W/chr${chr}.bim") variants, $(wc -l < "$W/chr${chr}.fam") samples"
