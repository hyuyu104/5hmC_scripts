# Global 5hmC level comparison by binary phenotype

Exploratory, standalone (`scratch/`). Tests whether a per-sample **global**
5hmC summary differs between binary-phenotype groups. Does NOT modify any
existing pipeline. Motivation: literature reports global 5hmC decreases in
malignant tissue — does a global AD-vs-control shift appear here, and how much
is confounding?

## Comparisons (per-study + IVW meta; unadjusted & adjusted)

| # | Data | 5hmC | Phenotype | Strata | Covariates |
|---|------|------|-----------|--------|-----------|
| 1 | ROSMAP | observed (`hmc_data_871.bed.gz`) | `ad_nia_aa` | ROS/MAP | msex, educ, age_death, pmi |
| 2 | ROSMAP | predicted | `ad_nia_aa` | ROS/MAP | msex, educ, age_death, pmi |
| 3a | ADSP | predicted | AD case/control | Cohort | age, sex |
| 3b | ADSP | predicted | `pTau_RAW`>median | Study | age, sex, edu |

## Global metric (per sample), computed three ways
- **meanz** — each peak z-scored within study, then averaged across peaks.
- **mean** — simple mean across peaks.
- **median** — median across peaks.
Observed uses two peak sets: **full** (~189k) and **modeled** (∩ predicted peaks).
Predicted uses its modeled peaks.

> **ADSP meanz z-scoring population:** for the AD test, z-scoring is done within each Cohort stratum; for the pTau test, within each Study stratum — restricted to subjects with predictions and non-NA pTau. This within-stratum population can differ slightly from each test's lm complete-case set (which additionally requires non-NA covariates).

## Files
- `lib_global.R` — `global_metrics`, `ivw_meta`, `fit_strata_meta` (+ `test_lib.R`).
- `01_global_metrics_rosmap.R` → `results/rosmap_global.tsv`
- `02_global_metrics_adsp.R` → `results/adsp_global.tsv`
- `03_compare_groups.R` → `results/comparison_results.tsv`
- `04_plots.R` → `results/plots/*.png`
- `slurm_run.sh` — runs 01→04 (`sbatch slurm_run.sh`).

## Run
```
mkdir -p logs
sbatch slurm_run.sh        # or: module load r/4.5.0 then Rscript each in order
Rscript test_lib.R         # unit tests for lib_global.R
```

## Interpretation & limitations
- Metric is built from **normalized** peak signal; the **adjusted** effect is a
  global shift *beyond* age/sex/education/PMI/study.
- **Cell-type composition is unavailable**, so an adjusted AD difference cannot
  be separated from neuron-loss / changing neuron:glia ratio. Do not
  over-interpret.
- Unadjusted vs adjusted are reported side by side: the gap quantifies how much
  apparent global difference the measured confounders explain.
- Predicted 5hmC is a genetically-imputed surrogate; observed (test 1) is the
  primary biological readout, predicted (2, 3) are secondary.
