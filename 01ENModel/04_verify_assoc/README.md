# 04_verify_assoc — Prediction Validity

Validates that EN-predicted 5hmC levels recover known phenotype associations in ROSMAP. Compares meta-analysis p-values from predicted 5hmC vs. observed 5hmC residuals across 10 Alzheimer's disease-related phenotypes.

## Inputs

| File | Path |
|---|---|
| Selected peaks + model coef TSVs | `<PROJECT_DIR>/data/01_en_peaks/` (symlinked by `03_peak_list/03_decide_peaks.sh`) |
| Norm params (col_mean, col_sd) | `data/01_en_peaks/batches/batch*_norm.rds` |
| Observed 5hmC residuals | `{SRC}/results/pheno_residuals.rds` (SRC derived from `data/01_en_peaks/source.txt`) |
| PLINK genotypes (871 samples) | `<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants` |
| Clinical phenotypes + covariates | `<ROSMAP_DATA_DIR>/ROSMAP_871_clinical_pathological_vars.txt` |
| ID map (projid ↔ SpecimenID) | `<ROSMAP_DATA_DIR>/end_sample_871_ID_info.txt` |
| AD NIA-AA (n=837) | `<PROJECT_DIR>/data/ROSMAP/ROSMAP_ad_nia_aa_tangsqrt_837.txt` |

## Scripts

| Script | Purpose |
|---|---|
| `01_build_inputs.R` | Scan batch*_norm.rds and model TSVs → cached lookups for selected peaks |
| `02_predict.R` | SLURM array (chr 1–22): extract plink dosages, apply EN model → predicted 5hmC |
| `03_associate.R` | Regression: `pheno ~ 5hmC + msex + educ + age_death + pmi`, per study, per phenotype |
| `04_meta_compare.R` | IVW meta-analysis (MAP + ROS), Spearman correlation of log10(p), plots |

## Outputs

```
results/
  norm_selected.rds          — norm params for selected peaks (from 01)
  coefs_selected.rds         — model coefficients for selected peaks (from 01)
  paths.rds                  — upstream paths manifest (from 01)
  predict/chr{N}.rds         — predicted 5hmC matrix per chromosome (from 02)
  assoc/{type}_{pheno}.tsv   — per-study association results (from 03)
                               columns: peak_id, study, beta, se, stat, pval
  meta_results.tsv           — IVW meta-analysis results (from 04)
  correlation_summary.tsv    — Spearman ρ between predicted and observed p-values (from 04)
  plots/scatter_{pheno}.pdf  — scatter plots: -log10(p_pred) vs -log10(p_obs) (from 04)
  plots/correlation_barplot.pdf — ρ by phenotype (from 04)
```

## Phenotypes

| Phenotype | Model |
|---|---|
| gpath, amyloid, amylsqrt, tangles, cts_mmse30_lv, braaksc, ceradsc, cogdx, dcfdx_lv | Linear (`lm`) |
| ad_nia_aa | Logistic (`glm`, binomial) |

## How to run

```bash
# On the HPC cluster, from this directory:
sh submit_all.sh
```

Steps run as a SLURM dependency chain on `--partition=spill`. Email notifications sent on FAIL (all steps) and END (final step).

## Interpretation

A positive Spearman ρ between log10(p_predicted) and log10(p_observed) indicates that genetically predicted 5hmC captures biologically meaningful signal related to a given phenotype. Strong agreement (ρ > 0.3, p < 0.05) for AD-related phenotypes (amyloid, tangles, gpath) supports the EN models for downstream use in external cohorts.
