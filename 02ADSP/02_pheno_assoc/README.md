# 02_pheno_assoc — Predict 5hmC and test association with ADSP phenotypes

Local directory: `<LOCAL_PROJECT_DIR>/02ADSP/02_pheno_assoc`  
Server directory: `<USER>@<HPC_HOST>:<PROJECT_DIR>/02ADSP/02_pheno_assoc`

This sub-analysis implements Steps 2–3 of the ADSP association pipeline. Step 1 (genotype overlap and dosage extraction) must be completed first.

## Scripts

| Script | SLURM wrapper | Purpose |
|--------|---------------|---------|
| `01_predict.R` | `slurm_01.sh` | Predict 5hmC for all filtered peaks across white ADSP subjects |
| `02_assoc.R` | `slurm_02.sh` | Test 5hmC ~ phenotype association; meta-analyze across studies |
| `03_plots.R` | `slurm_03.sh` | Visualise results: summary counts, volcano, Manhattan, forest plots |

Run both steps in sequence:
```sh
sh submit_all.sh
```

## Step 2: predict 5hmC (`01_predict.R`)

**Population:** white subjects only (PHC_Race == 5), as identified in Step 1.

For each filtered peak (those with a trained elastic net model):
1. Retrieve available SNP dosages from `01_geno_overlap/results/dosage/chr{N}_dosage.rds`.  
   Dosages are already effect-allele oriented (flips applied in Step 1).
2. Standardise using MAP training statistics (`batch*_norm.rds`): `(dosage − col_mean) / col_sd`.  
   SNPs absent from ADSP are imputed at the training mean → standardised value = 0 → zero contribution.
3. Apply EN coefficients: `ŷ = intercept + Σ(coeff × dosage_std)`.
4. Skip peaks with ≤ 1 SNP available in ADSP dosage matrices.

**Idempotent:** exits immediately if `results/predicted_5hmc.rds` already exists.

**Output:**
- `results/predicted_5hmc.rds` — `list(pred = matrix[peak × SUBJID], peak_ids, sample_ids)`

## Step 3: phenotype association (`02_assoc.R`)

Phenotypes tested (6 total):

| Phenotype | Source file | Outcome | Age covariate | Study column |
|-----------|-------------|---------|---------------|--------------|
| Tau_RAW | ADSP-PHC-FluidBiomarker | Tau_RAW | PHC_Age_Biomarker | Study |
| pTau_RAW | ADSP-PHC-FluidBiomarker | pTau_RAW | PHC_Age_Biomarker | Study |
| PHC_EXF | ADSP-PHC-Cognition | PHC_EXF | PHC_Age_Cognition | Study |
| PHC_LAN | ADSP-PHC-Cognition | PHC_LAN | PHC_Age_Cognition | Study |
| PHC_MEM | ADSP-PHC-Cognition | PHC_MEM | PHC_Age_Cognition | Study |
| AD | ADSPCaseControlPhenotypes | AD | Age | Cohort |

For each phenotype and each peak:
1. Stratify by Study (or Cohort for AD).
2. Fit OLS: `outcome ~ pred_hmc + age + sex [+ education]` within each stratum (≥ 5 complete observations).  
   Education is omitted for AD (not available in the CaseControl file).  
   **Note:** All ADSP age columns are stored as character strings (`PHC_Age_Cognition` has 13-digit
   fractional years; `PHC_Age_Biomarker` has 2 decimal places; case-control `Age` uses "90+").
   The script coerces age to numeric (`as.numeric()`) before regression; "90+" → NA → dropped.
   Without this, `lm()` would treat age as a factor with one level per unique value, saturating
   the model and producing artifactually inflated t-statistics.
3. Fixed-effect inverse-variance weighted (IVW) meta-analysis across strata.

For Cognition: last visit per subject (`PHC_Visit == max(PHC_Visit)`) is used.

**Output per phenotype `{pheno}`:**
- `results/assoc_{pheno}.tsv` — meta-analysis results (one row per peak):  
  `peak_id, beta_meta, se_meta, z_meta, p_meta, n_studies, n_total`
- `results/assoc_{pheno}_per_study.tsv` — per-stratum regression results:  
  `peak_id, study, beta, se, t_stat, p_value, n`

**Combined output:**
- `results/assoc_all.tsv` — all six phenotypes stacked with a `pheno` column

## Step 4: visualisation (`03_plots.R`)

Reads `assoc_all.tsv` and the peak annotation file.  
Multiple testing correction is applied **independently per phenotype** using:
- **FDR** (`p.adjust(method = "BH")`) at 5%
- **Bonferroni** (`p.adjust(method = "bonferroni")`) at 5%

**Output (in `results/plots/`):**

| File | Description |
|------|-------------|
| `summary_counts.pdf` | Grouped bar chart: number of significant peaks per phenotype × threshold |
| `volcano_all.pdf` | 2 × 3 volcano grid; top 10 hits labelled by gene name (ggrepel if available) |
| `manhattan_all.pdf` | One Manhattan page per phenotype; red dashed = Bonferroni, orange dotted = FDR 5% |
| `forest_all.pdf` | Forest plot of top 20 significant peaks per phenotype (beta ± 95% CI) |

**Tabular output:**
- `results/significance_summary.tsv` — `pheno, n_tested, n_fdr05, n_bonf05`

Requires R packages: `data.table`, `ggplot2`, `patchwork`, `ggrepel`.

## Input data paths (on server)

- EN models: `<PROJECT_DIR>/data/01_en_peaks/models/`
- Norm stats: `<PROJECT_DIR>/data/01_en_peaks/batches/batch*_norm.rds`
- Dosage matrices: `../01_geno_overlap/results/dosage/chr{01..22}_dosage.rds`
- White sample list: `../01_geno_overlap/results/white_samples.tsv`
- Fluid biomarker phenotypes: `<ADSP_PHENO_DIR>/ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv`
- Case/control phenotypes: `<ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv`
- Cognition phenotypes: `<ADSP_PHENO_DIR>/ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv`
