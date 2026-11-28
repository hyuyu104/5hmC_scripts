# 03_assoc_one_step

**Fully independent** replacement for `01_geno_overlap` + `02_pheno_assoc`.
No intermediate dosage files are written to disk. Allele orientation is
determined in memory from the REF/ALT columns returned by the bcftools GT
query, so the separate site-info query from `01_geno_overlap` is also
eliminated.

## External inputs (read-only)

| Source | Path |
|---|---|
| ADSP VCF | `<ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06[.v2.]biallelic.genotypes.chr{N}.ALL.vcf.bgz` |
| ADSP phenotype | `<ADSP_PHENO_DIR>/ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv` |
| ADSP phenotype | `<ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv` |
| ADSP phenotype | `<ADSP_PHENO_DIR>/ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv` |
| EN model coefs | `data/01_en_peaks/models/*_elastic_net_model.tsv` |
| Batch norm stats | `data/01_en_peaks/batches/batch*_norm.rds` |

## Scripts

| Script | Type | Description |
|---|---|---|
| `01_white_samples.R` | Single job | Filter ADSP biomarker phenotype to PHC_Race==5; save SUBJID list |
| `02_prep_models.R` | Single job | Consolidate all EN model coefficients + batch norm stats into one RDS |
| `03_predict_chr.R` | Array 1-22 | For each chromosome: parse model SNPs → bcftools GT query → determine orientation in memory → flip → standardize → predict; save per-chr prediction matrix |
| `04_combine_pred.R` | Single job | Merge per-chr matrices into `predicted_5hmc.rds` |
| `05_assoc.R` | Single job | Per-study regression of each phenotype on predicted 5hmC (+ age, sex[, education]), IVW meta-analysis across studies. Quantitative outcomes (tau/pTau/cognition): linear. **Binary AD: logistic (beta = log-OR), cohorts with ≥5 cases and ≥5 controls only** (see below) |
| `06_check_output.R` | Single job | One-off check that this pipeline reproduced `02_pheno_assoc/results/`. **AD checks now fail by design** (AD model changed 2026-10-28); the other phenotypes still match |

## Outputs (`results/`)

| File | Description |
|---|---|
| `white_samples.tsv` | White ADSP subjects (SUBJID, Study) |
| `models_norms.rds` | Consolidated model coefficients + norm stats |
| `chr{01-22}_pred.rds` | Per-chromosome prediction matrices (peaks × samples) |
| `predicted_5hmc.rds` | Full prediction matrix (all peaks × all samples) |
| `assoc_{pheno}.tsv` | Per-phenotype IVW meta-analysis results |
| `assoc_{pheno}_per_study.tsv` | Per-study regression results |
| `assoc_all.tsv` | All phenotypes combined |

## AD model change (2026-10-28)

AD was previously fit with a linear probability model (`lm`) per cohort, then IVW. An LPM's SE shrinks
with the cohort's case fraction p(1−p), so IVW gave near-all-control cohorts a huge weight: **WRAP (2 cases
/ 561) took a median 68% of the weight** and ADC (5,599, 70% cases) 16%. AD now uses per-cohort logistic
regression and requires ≥5 cases and ≥5 controls (`MIN_CASE_CTRL`), which drops WRAP and University of Miami
(1 control); under logistic IVW ADC carries ~60%. The betas are now log-ORs, the same scale as the ROSMAP
side of `05_meta_analysis`. The old LPM outputs are archived in `05Supplementary/02_ad_direction/results/old_LPM/`.
Diagnosis: `05Supplementary/02_ad_direction/README.md` (Part 2).

## Running

```bash
sh submit_all.sh
```

Pipeline: `(01 ∥ 02)` → `03` (array 1-22) → `04` → `05` → `06`

Steps 01 and 02 are submitted in parallel since they are independent.
