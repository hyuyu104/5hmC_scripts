# 02a_EN_MAP

Fit elastic-net (EN) prediction models for 5-hydroxymethylcytosine (5hmC) peaks using SNP dosages.
The study uses a **cross-study design**: MAP individuals train the model, ROS individuals provide a held-out test set.

---

## Scripts

| Script | SLURM wrapper | Description |
|---|---|---|
| `01_prepare_pheno.R` | `slurm_01.sh` | Residualize 5hmC intensity and build peak coordinate list |
| `02_fit_en.R` | `slurm_02.sh` | Fit elastic net per peak (SLURM job array, 100 peaks/job) |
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

1. **Age parsing**: Values coded as "90+" are parsed to the numeric value 90 via `readr::parse_number()`.
2. **Matrix construction**: The BED file is transposed to a (sample × peak) matrix; values are coerced to `numeric`.
3. **Per-study QR residualization**: For each study (MAP, ROS) separately:
   - Build a design matrix `~ msex + educ + age_death + pmi` for samples with complete covariates.
   - Compute residuals via `qr.resid()` (equivalent to OLS residualization but numerically stable via QR decomposition).
   - Samples missing one or more covariates are **mean-centered** (peak mean of the complete-covariate samples in that study is subtracted) rather than dropped.
   - If a study has fewer samples than design matrix columns (degenerate case), all samples fall back to mean-centering.
4. **Autosome filter**: Peaks on non-numeric chromosomes (chrX, chrY, chrMT, unplaced) are removed from the coordinate list. Residuals are still computed for all peaks but only autosomal peaks are modeled.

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
| `results/sample_study.tsv` | Study membership from Step 1 |
| PLINK bfile (`.bed/.bim/.fam`) | Genotype data for all 871 ROSMAP individuals (QC-filtered: missingness <1%, HWE p>1e-10, MAF>5%, 33 duplicated variants removed, GRCh38 coordinates) |

### Job batching

- 189,308 peaks are processed in batches of **100 peaks per SLURM array task** (`BATCH_SIZE = 100`), yielding up to 1,894 array jobs (`slurm_02.sh` sets `--array=1-2000` as a safe upper bound).
- Within each job, peaks are further grouped by chromosome to minimize plink calls.

### Per-chromosome genotype extraction

For each chromosome present in the current batch, a **single plink call** (`--recode A`) extracts all SNPs in the bounding window spanning `[min(peak_start) − 1 Mb, max(peak_end) + 1 Mb]` across all peaks on that chromosome.
This additive dosage (0/1/2 minor allele count) raw file is loaded into R and then subsetted per peak.

### Per-peak processing

For each peak:

1. **SNP selection**: Retain only SNPs within ±1 Mb of the peak boundaries. Skip the peak if fewer than 2 SNPs remain.
2. **Sample splits**: MAP IDs → training set; ROS IDs → test set.
3. **NA imputation**:
   - MAP SNP NAs → MAP column mean (computed with `na.rm = TRUE`; set to 0 if non-finite).
   - ROS SNP NAs → **MAP column mean** (ROS statistics are never used to avoid data leakage).
4. **Standardization** (Z-score, using MAP statistics only):
   - `col_means_map` = column means of MAP dosage matrix (post-imputation).
   - `col_sd_map` = column SDs of MAP dosage matrix; zero or non-finite SDs are set to 1.
   - `X_map_scaled = (X_map − col_means_map) / col_sd_map`
   - `X_ros_scaled = (X_ros − col_means_map) / col_sd_map` (same MAP parameters applied to ROS).
   - The `cv.glmnet` call uses `standardize = FALSE` because inputs are already standardized.
5. **Minimum sample check**: Skip if fewer than 20 MAP samples have non-NA residuals.
6. **Cross-validation**: `cv.glmnet(alpha = 0.5, foldid = ..., keep = TRUE, standardize = FALSE, type.measure = "mse")` with up to 5 folds (fewer if MAP n < 5). The `foldid` vector is sampled with `set.seed(2024)` once per job.
7. **CV-R²**: Computed from out-of-fold predictions (`fit$fit.preval[, lambda.min_index]`) on MAP using `cor(y, ŷ)²`.
8. **Test-R²**: Predicted on ROS using `predict(fit, X_ros_scaled, s = "lambda.min")`; computed as `cor(y_ros, ŷ_ros)²`.
9. **Coefficient extraction**: Coefficients at `lambda.min`; intercept and zero coefficients are tracked separately.

### Outputs (written to `results/batches/`)

| File pattern | Description |
|---|---|
| `batch<NNNN>_summary.tsv` | One row per peak: `peak_id`, `mean_cv_R2`, `test_R2`, `n_nonzero_coef`, `alpha`, `lambda`, `n_train`, `n_test`, `chr_num` |
| `batch<NNNN>_models.rds` | List of coefficient data.tables per peak (all peaks in batch, not just passing ones) |
| `batch<NNNN>_norm.rds` | List of normalization tables per peak: `feature`, `col_mean`, `col_sd` (MAP statistics for selected SNPs; required for downstream prediction) |

---

## Step 3 — Combine and select (`03_combine.R`)

### Inputs

All `batch*_summary.tsv` and `batch*_models.rds` files from `results/batches/`.

### Thresholds

| Metric | Threshold |
|---|---|
| `mean_cv_R2` | ≥ 0.10 |
| `test_R2` | ≥ 0.10 |

Both thresholds must be satisfied simultaneously.

### Outputs (written to `results/summary/` and `results/models/`)

| File | Description |
|---|---|
| `summary/all_peaks_cv_r2.tsv` | Summary for all 189,308 peaks |
| `summary/selected_peaks.tsv` | Subset passing both thresholds, sorted by `test_R2` descending |
| `models/<peak_id>_elastic_net_model.tsv` | Per-peak coefficient table for each selected peak |

---

## Comparison with the earlier implementation

Reference: `<LEGACY_EN_DIR>/submit_final_elastic_net.sh` + `run_peak_pipeline_final.R`

| Aspect | Our implementation | the earlier pipeline's implementation |
|---|---|---|
| **Train/test design** | **Cross-study**: MAP = train, ROS = held-out test. True out-of-sample R² reported. | **All samples combined**: MAP + ROS used together for training. `test_R2` is set equal to `mean_cv_R2` (no external test set). |
| **Peak scope** | All 189,308 autosomal peaks processed in one pipeline. Threshold applied post-hoc in Step 3. | Pre-filters peaks using results from a separate cross-study run (`cross_peaks_results.tsv`). Only peaks passing `test_R2 ≥ 0.1 AND mean_cv_R2 ≥ 0.1` are re-fit. |
| **Covariate input** | Raw clinical file + ID map; missing covariate handling done on-the-fly. | Pre-imputed `covariates_imputed.tsv` with optional caching to `.rds`. |
| **Residualization** | Per-study QR (MAP and ROS separately); ensures residuals are comparable across studies without leakage. | Per-study QR as well, but within a single combined pipeline function. Falls back to mean-centering when QR is rank-deficient. |
| **Genotype extraction (plink)** | One plink call per chromosome per batch (bounding-window approach). Uses **plink 1.9** (`--recode A`). | One plink call per peak (`--make-bed` then `--export A`/`--recode A`). Supports both **plink2** (preferred) and plink 1.9. |
| **Imputation** | MAP NAs → MAP column mean; ROS NAs → MAP column mean. | All-sample column mean (no train/test distinction). |
| **Standardization** | Z-score with MAP mean/SD applied to both MAP and ROS. Parameters saved to `_norm.rds` for downstream prediction. | Z-score with combined-sample mean/SD (`scale_train()` on all individuals). Normalization parameters not separately saved. |
| **Model refit** | Uses `cv.glmnet` object directly for coefficients and predictions (no second `glmnet()` call). | After CV, refits with `glmnet()` at `lambda.min` on the full dataset for final coefficients. |
| **Parallelism** | SLURM job array; 100 peaks/job batched by chromosome. | SLURM job array; one peak per loop iteration within each array task (`GROUP_SIZE` peaks/task). |
| **Norm params output** | Saves MAP `col_mean` and `col_sd` per selected SNP (`_norm.rds`) — needed for ADSP prediction. | Not saved separately. |

### Key design rationale

The primary architectural difference is **cross-study vs. combined-study** training. Our implementation uses MAP as a training cohort and holds out ROS as a truly independent test set. This gives an unbiased estimate of out-of-sample prediction accuracy, which is critical for evaluating model generalizability before applying models to external cohorts (e.g., ADSP). the earlier pipeline's `submit_final_elastic_net.sh` is a "final" step that re-fits on all samples once candidate peaks have already been identified—its `test_R2` column mirrors `mean_cv_R2` and is not an independent measure.

The normalization parameters saved in `_norm.rds` (MAP column mean and SD per selected SNP) are essential for applying these models to new genotype data (e.g., ADSP dosages must be standardized using the same MAP statistics before multiplying by the EN coefficients).
