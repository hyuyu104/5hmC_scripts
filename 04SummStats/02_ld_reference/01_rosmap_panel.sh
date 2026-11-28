#!/bin/bash
# ROSMAP in-sample LD panel = the 871-sample QC bfile (hg38). Symlink it under a stable
# name and compute allele frequencies.  sh 01_rosmap_panel.sh
set -euo pipefail
SRC=<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants
DST=<PROJECT_DIR>/04SummStats/02_ld_reference/results/rosmap
mkdir -p "$(dirname "$DST")"
for ext in bed bim fam; do
  [ -f "$SRC.$ext" ] || { echo "MISSING $SRC.$ext"; exit 1; }
  ln -sfn "$SRC.$ext" "$DST.$ext"
done
module load plink/1.90b6.21
plink --bfile "$DST" --freq --out "${DST}_freq" --silent

# Per-chromosome bfiles so OTTERS extracts each gene's window from a chr-sized file
# (genome-wide extraction from 6.5M variants is ~1 min/gene -> too slow for training).
PC="$(dirname "$DST")/rosmap_chr"
mkdir -p "$PC"
for chr in $(seq 1 22); do
  plink --bfile "$DST" --chr "$chr" --make-bed --out "$PC/chr${chr}" --silent
done
echo "ROSMAP panel ready: $DST ; per-chr under $PC ; $(wc -l < "$DST.bim") variants, $(wc -l < "$DST.fam") samples"
