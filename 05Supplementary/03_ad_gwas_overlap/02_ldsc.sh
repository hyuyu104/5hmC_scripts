#!/bin/bash
# Munge each prepped GWAS to HapMap3 and run LDSC cross-trait regression for every pair.
# gcov_int (cross-trait intercept) ~ rho_pheno * Ns / sqrt(N1 N2): the sample-overlap signal.
set -euo pipefail
module load ldsc/1.0.1
cd <PROJECT_DIR>/scratch/03_ad_gwas_overlap
LD=<LDSC_REF_DIR>/eur_w_ld_chr/
HM3=<LDSC_REF_DIR>/w_hm3.snplist
SETS=(U_main U_cc U_newc U_xukbb B_main B_noproxy B_nobiobank W21_xukbb W21_full)
mkdir -p munged rg

for s in "${SETS[@]}"; do
  munge_sumstats.py --sumstats prep/$s.tsv.gz --snp SNP --a1 A1 --a2 A2 --p P --N-col N \
    --signed-sumstats Z,0 --merge-alleles $HM3 --chunksize 500000 --out munged/$s
done

# each set vs all later sets -> every unordered pair once
for i in $(seq 0 $((${#SETS[@]} - 2))); do
  rest=$(printf "munged/%s.sumstats.gz," "${SETS[@]:$((i + 1))}")
  ldsc.py --rg munged/${SETS[$i]}.sumstats.gz,${rest%,} \
    --ref-ld-chr $LD --w-ld-chr $LD --out rg/${SETS[$i]}
done
echo "LDSC done."
