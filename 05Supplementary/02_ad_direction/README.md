# 05Supplementary/02_ad_direction — AD directions: summary-stat 5WAS vs individual-level ADSP

Question: the FDR<0.05 5WAS peaks (OTTERS weights × Bellenguez2022, ROSMAP LD) are compared in
direction with the individual-level AD analysis (02b EN predicted in ADSP). Does a direction
difference come from the **model** (OTTERS vs EN), the **SNPs** (overlap/missingness), or the
**cohort** (ADSP vs GWAS)?

## Scripts

| Script | Job | What |
|---|---|---|
| `01_diag_chr.R` | `sbatch slurm_01.sh` (array 1-22, spill) | Per peak × model (EN, EN_adsp = EN restricted to SNPs found in ADSP WGS, P0.001, P0.05, lassosum, SDPR, PRScs): SNP counts (weights, in ROSMAP panel, allele-matched in GWAS, shared with EN, in ADSP); FUSION TWAS Z recomputed with ROSMAP LD (checked against OTTERS `FUSION_Z`); corr of each model's GReX with EN GReX in ROSMAP 871. |
| `02_summarize.R` | after 01 (needs `03` output for the power section) | Merges with 5WAS omnibus, ADSP-only AD (`02ADSP/03_assoc_one_step/results/assoc_AD.tsv`) and the ROSMAP-observed + ADSP-predicted meta (`02ADSP/05_meta_analysis`). |
| `03_apoe_check.R` | single job | ε4 (from `APOE_WGS`) vs AD in the exact ADSP AD sample of 05_assoc.R; APOE-peak predictor vs ε4. |

Outputs in `results/` include `snp_overlap_summary.tsv` (median [IQR] SNPs per peak per model) and
`sig_peaks_snps.tsv` (per-peak SNP counts for the FDR peaks).

Notes:
- `02ADSP/05_meta_analysis` mixes **observed** 5hmC (ROS/MAP) with **predicted** 5hmC (ADSP).
- 05_assoc.R drops age "90+" subjects (age → NA).

---

## Part 2: ADSP's own AD summary statistics — OTTERS vs EN within one cohort

| Script | Job | What |
|---|---|---|
| `04_adsp_sumstats_chr.R` | `sbatch slurm_04.sh` (array 1-22, spill, 8 CPU) | ADSP AD GWAS over the union of all EN + OTTERS weight SNPs (per chr 50k–500k positions): same white AD sample as 05_assoc.R (10,161), **per-cohort logistic** AD ~ SNP + age + sex (plink2 `--glm firth-fallback`), cohorts with ≥5 cases and ≥5 controls (16; drops WRAP and University of Miami), cohort MAC ≥ 10, IVW on log-OR → `results/adsp_ss/adsp_AD_sumstats_chr*.tsv.gz`. Then FUSION TWAS Z for EN + 5 OTTERS models with ROSMAP LD and ADSP in-sample LD → `results/adsp_ss/twas_adsp_chr*.tsv`. |
| `05_indiv_logistic.R` | `slurm_05.sh` (runs 05 then 06) | Individual-level EN predicted 5hmC vs AD, re-analysed on the same footing (logistic, same 16 cohorts) → `indiv_EN_AD_logistic.tsv`; IVW weight shares → `indiv_weight_shares.tsv`. |
| `06_compare_adsp.R` | (in `slurm_05.sh`) | Concordance tables (`adsp_ss_concordance.tsv`), FDR-peak table (`adsp_ss_sig_peaks.tsv`), ACAT-O on ADSP summary stats (`adsp_ss_acat.tsv`). |

Implementation notes:
- **ADSP VCF access:** 04 streams each VCF once (`bgzip -@7 -dc | grep -F` on `chrN\tPOS\t` prefixes | `bcftools view -S`) instead of per-site `-R` lookups: about 10 min for chr21, under 1 h for chr1. Extracted `geno.{bed,bim,fam}` are cached in `<SCRATCH_DIR>/scratch_02_ad_direction/chrNN/` for reruns.
- **Logistic, not the 05_assoc.R LPM:** with a linear probability model the SE scales with √p(1−p), so IVW gives near-all-control cohorts large weight.
- At SNP level, an LPM in a cohort with 1 control gives a perfect fit for SNPs carried only by that subject. Hence the ≥5 cases/controls and MAC ≥ 10 filters.
