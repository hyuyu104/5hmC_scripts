# 02b_EN_ROSMAP

Fit elastic-net (EN) prediction models for 5-hydroxymethylcytosine (5hmC) peaks using SNP dosages, training on **all 871 ROSMAP individuals** (MAP + ROS combined).
This is the final production model intended for application to external cohorts (e.g., ADSP).
Unlike `02a_EN_MAP`, there is no held-out test set; model quality is assessed by cross-validation R² alone.

---

## Scripts

| Script | SLURM wrapper | Description |
|---|---|---|
| `01_prepare_pheno.R` | `slurm_01.sh` | Residualize 5hmC intensity and build peak coordinate list |
| `02_fit_en.R` | `slurm_02.sh` | Fit elastic net per peak on all samples (SLURM job array, 100 peaks/job) |
| `03_combine.R` | `slurm_03.sh` | Aggregate batch results; write model TSVs for selected peaks |
| `submit_all.sh` | — | Chain-submit all three steps with SLURM `afterok` dependencies |

---

## Step 1 — Phenotype preparation (`01_prepare_pheno.R`)

### Inputs

| File | Description |
|---|---|
| `hmc_data_871.bed.gz` | 5hmC BED file: 189,308 peaks × 871 samples. Columns 1–6 are standard BED fields plus a `peakID` column; columns 7+ are SpecimenID sample values. |
| `ROSMAP_871_clinical_pathological_vars.txt` | Clinical variables: `projid`, `msex`, `educ`, `age_death`, `pmi`, `Study` (MAP/ROS). |
| `end_sample_871_ID_info.txt` | Maps `Projid` ↔ `SpecimenID`. |

### Preprocessing

Identical to `02a_EN_MAP/01_prepare_pheno.R`:

1. **Age parsing**: Values coded as "90+" are parsed to the numeric value 90 via `readr::parse_number()`.
2. **Matrix construction**: The BED file is transposed to a (sample × peak) matrix; values are coerced to `numeric`.
3. **Per-study QR residualization**: For each study (MAP, ROS) separately:
   - Build a design matrix `~ msex + educ + age_death + pmi` for samples with complete covariates.
   - Compute residuals via `qr.resid()`.
   - Samples missing one or more covariates are **mean-centered** (peak mean of complete-covariate samples in that study) rather than dropped.
   - If a study has fewer samples than design matrix columns, all samples fall back to mean-centering.
4. **Autosome filter**: Peaks on non-numeric chromosomes are removed from the coordinate list.

Study membership is still recorded in `sample_study.tsv` (used to cross-reference with `02a_EN_MAP` results if needed), but it does **not** drive a train/test split in Step 2.

### Outputs (written to `results/`)

| File | Description |
|---|---|
| `pheno_residuals.rds` | Matrix (871 samples × 189,308 peaks) of covariate-residualized 5hmC values |
| `peak_list.tsv` | Autosomal peak coordinates: `peak_id`, `chr_str`, `chr_num`, `peak_start`, `peak_end` |
| `sample_study.tsv` | Two-column table: `SpecimenID`, `Study` (MAP or ROS) |

---

## Step 2 — Elastic net fitting (`02_fit_en.R`)

### Inputs

| File | Description |
|---|---|
| `results/pheno_residuals.rds` | Residual matrix from Step 1 |
| `results/peak_list.tsv` | Peak coordinates from Step 1 |
| `results/sample_study.tsv` | Study membership from Step 1 (used only to enumerate all sample IDs) |
| PLINK bfile (`.bed/.bim/.fam`) | Genotype data for all 871 ROSMAP individuals (same QC-filtered file as `02a_EN_MAP`) |

### Job batching

Same as `02a_EN_MAP`: 100 peaks per SLURM array task (`BATCH_SIZE = 100`), up to 2,000 array jobs.

### Per-chromosome genotype extraction

Same bounding-window approach as `02a_EN_MAP`: one `plink --recode A` call per chromosome per batch, extracting the window spanning `[min(peak_start) − 1 Mb, max(peak_end) + 1 Mb]`.

### Per-peak processing

For each peak:

1. **SNP selection**: Retain only SNPs within ±1 Mb of the peak boundaries. Skip the peak if fewer than 2 SNPs remain.
2. **Sample pool**: All 871 ROSMAP individuals are used; no train/test split.
3. **NA imputation**: SNP NAs → **all-sample column mean** (computed with `na.rm = TRUE`; set to 0 if non-finite).
4. **Standardization** (Z-score, using all-sample statistics):
   - `col_means` = column means of the full dosage matrix (post-imputation).
   - `col_sd` = column SDs; zero or non-finite SDs are set to 1. SNPs with zero variance are **dropped** before model fitting (`keep <- col_sd > 0`; skip peak if fewer than 2 SNPs remain after dropping).
   - `X_scaled = (X − col_means) / col_sd`
   - The `cv.glmnet` call uses `standardize = FALSE` because inputs are already standardized.
5. **Minimum sample check**: Skip if fewer than 20 samples have non-NA residuals.
6. **Cross-validation**: `cv.glmnet(alpha = 0.5, foldid = ..., keep = TRUE, standardize = FALSE, type.measure = "mse")` with up to 5 folds. The `foldid` vector is sampled with `set.seed(42L)` once per job.
7. **CV-R²**: Computed from out-of-fold predictions (`fit$fit.preval[, lambda.min_index]`) using `cor(y, ŷ)²`. This is the only performance metric — there is no external test set.
8. **Coefficient extraction**: Coefficients at `lambda.min`; intercept tracked separately via `model_component`.

Normalization parameters (column means and SDs used for standardization) are saved per selected SNP for use when applying models to external genotype data.

### Outputs (written to `results/batches/`)

| File pattern | Description |
|---|---|
| `batch<NNNN>_summary.tsv` | One row per peak: `peak_id`, `mean_cv_R2`, `n_nonzero_coef`, `alpha`, `lambda`, `chr_num` |
| `batch<NNNN>_models.rds` | List of coefficient data.tables per peak (all peaks in batch, not just passing ones) |
| `batch<NNNN>_norm.rds` | List of normalization tables per peak: `feature`, `col_mean`, `col_sd` (all-sample statistics for selected SNPs; required for downstream prediction) |

---

## Step 3 — Combine and select (`03_combine.R`)

### Inputs

All `batch*_summary.tsv` and `batch*_models.rds` files from `results/batches/`.

### Threshold

| Metric | Threshold |
|---|---|
| `mean_cv_R2` | ≥ 0.10 |

Only CV-R² is used (no `test_R2`).

### Outputs (written to `results/summary/` and `results/models/`)

| File | Description |
|---|---|
| `summary/all_peaks_cv_r2.tsv` | Summary for all 189,308 peaks |
| `summary/selected_peaks.tsv` | Subset with `mean_cv_R2 ≥ 0.10`, sorted descending by `mean_cv_R2` |
| `models/<peak_id>_elastic_net_model.tsv` | Per-peak coefficient table for each selected peak |

---

## Comparison with `02a_EN_MAP`

| Aspect | `02a_EN_MAP` | `02b_EN_ROSMAP` |
|---|---|---|
| **Purpose** | Evaluate cross-study generalizability with a true held-out test set | Build final production models on maximum training data |
| **Train/test design** | MAP = train, ROS = held-out test | All 871 samples (MAP + ROS) for training; no test set |
| **Performance metrics** | `mean_cv_R2` (MAP OOF) + `test_R2` (ROS held-out) | `mean_cv_R2` only |
| **Imputation** | MAP NAs → MAP column mean; ROS NAs → MAP column mean | All NAs → all-sample column mean |
| **Standardization** | Z-score with MAP mean/SD; applied identically to ROS | Z-score with all-sample mean/SD |
| **Zero-variance SNP handling** | SD set to 1 (SNP kept) | SNP explicitly dropped from feature matrix (`keep <- col_sd > 0`) |
| **Normalization params saved** | Yes — `_norm.rds` with MAP `col_mean` and `col_sd` per selected SNP | Yes — `_norm.rds` with all-sample `col_mean` and `col_sd` per selected SNP |
| **Selection threshold** | `mean_cv_R2 ≥ 0.10` AND `test_R2 ≥ 0.10` (both required) | `mean_cv_R2 ≥ 0.10` only |
| **Random seed** | `set.seed(2024L)` | `set.seed(42L)` |

### Design rationale

`02a_EN_MAP` answers: *which peaks are predictable from SNPs in an independent cohort?* By holding out ROS, it provides an honest estimate of generalizability. `02b_EN_ROSMAP` answers: *given that a peak is predictable, what is the best model using all available ROSMAP data?* Training on all 871 individuals maximizes statistical power for coefficient estimation.

The two pipelines are complementary: peaks selected by `02a_EN_MAP` (dual threshold ≥ 0.10) provide a confident set of heritable peaks, while `02b_EN_ROSMAP` provides the corresponding full-sample models for downstream prediction in external cohorts.

**Note on external prediction**: When applying `02b_EN_ROSMAP` models to external genotype data (e.g., ADSP), dosage values must be standardized using the `col_mean` and `col_sd` stored in the `_norm.rds` files — these are all-sample ROSMAP statistics, not MAP-only. This is in contrast to `02a_EN_MAP`, where the norm files store MAP-only statistics.
