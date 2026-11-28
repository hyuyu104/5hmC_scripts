# 01_prepare_data

Extract and prepare the UKB covariate table for 5hmC association analysis.

## Outcome and covariates

Outcome matches ROSMAP convention (sex, age, education); UKB-specific additions are genetic PCs and assessment centre.

| Variable | Role | UKB field | Source file | Notes |
|---|---|---|---|---|
| `bmi` | **outcome** | f.21001.0.0 | <UKB_BASKET_GENETIC>.tab | BMI (kg/m²) at baseline |
| `sex` | covariate | f.31.0.0 | <UKB_BASKET_BASELINE>.tab | 0=female, 1=male (same coding as ROSMAP `msex`) |
| `age` | covariate | f.21022.0.0 | <UKB_BASKET_BASELINE>.tab | Age at recruitment in years |
| `educ` | covariate | f.845.0.0 | <UKB_BASKET_BASELINE>.tab | Years of education = age_completed_edu − 5 |
| `PC1`–`PC10` | covariate | f.22009.0.1–10 | <UKB_BASKET_GENETIC>.tab | Genetic PCs for population stratification |
| `centre` | covariate | f.54.0.0 | <UKB_BASKET_GENETIC>.tab | Assessment centre (batch covariate) |

No PMI covariate (UKB is a living cohort; PMI is ROSMAP-specific).

## Sample filters

1. Self-reported white ancestry (f.21000 ∈ {1, 1001, 1002, 1003})
2. Sex concordance between self-reported (f.31) and genetic sex (f.22001)
3. No missing values in any key covariate

## Output

`results/covariates.txt` (tab-separated) — one row per sample. Also prints overlap count with the imputed genotype sample file.

## Scripts

| Script | Description |
|---|---|
| `01_extract_covariates.R` | Extract, filter, and recode covariates |
| `slurm_01.sh` | SLURM job to run the above |

## How to run

```bash
sbatch slurm_01.sh
```
