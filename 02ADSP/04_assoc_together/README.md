# 04_assoc_together — Pooled Association with Study as Covariate

Association between predicted 5hmC and ADSP phenotypes using a single pooled linear model with study as a covariate, rather than per-study stratification followed by meta-analysis.

## Design

Instead of running association within each study and combining via IVW meta-analysis (as in `02_pheno_assoc` and `03_assoc_one_step`), this folder fits a single pooled model:

```
outcome ~ pred_hmc + age + sex [+ edu] + study
```

`study` is a factor; lm() drops it automatically when all subjects share the same study level.

## Phenotypes

| Phenotype | Source | Formula includes edu? |
|-----------|--------|-----------------------|
| Tau_RAW   | FluidBiomarker | yes |
| pTau_RAW  | FluidBiomarker | yes |
| PHC_EXF   | Cognition | yes |
| PHC_LAN   | Cognition | yes |
| PHC_MEM   | Cognition | yes |
| AD        | CaseControl | no |

## Input

- Predictions: `../03_assoc_one_step/results/predicted_5hmc.rds` (reused, no re-prediction needed)
- Phenotypes: `<ADSP_PHENO_DIR>/`

## Output (results/)

| File | Description |
|------|-------------|
| `assoc_{PHENO}.tsv` | Per-peak results: `peak_id, beta, se, t_stat, p_value, n` |
| `assoc_all.tsv` | All phenotypes combined with `pheno` column |
| `significance_summary.tsv` | Per-phenotype FDR/Bonferroni counts |
| `plots/summary_counts.pdf` | Bar chart of significant peak counts |
| `plots/volcano_all.pdf` | Volcano plots (2×3 grid) |
| `plots/manhattan_all.pdf` | Manhattan plots (one page per phenotype) |
| `plots/forest_all.pdf` | Forest plots for top significant peaks |

## Scripts

| Script | Description |
|--------|-------------|
| `01_assoc.R` | Pooled association analysis |
| `02_plots.R` | Summary table and plots |
| `slurm_01.sh` | SLURM wrapper for association |
| `slurm_02.sh` | SLURM wrapper for plots |
| `submit_all.sh` | Submit full pipeline |

## Running

```sh
sh submit_all.sh
```

## Filters

- Minimum pooled n: 10 subjects per peak (after complete-case selection)
- `sd(pred_hmc) >= 1e-8`
- At least 2 unique outcome values
