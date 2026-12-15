# 02_bmi_assoc

Predict 5hmC in UKB from ROSMAP EN models and test association with BMI.  
Mirrors `02ADSP/03_assoc_one_step` with UKB-specific adaptations.

## Pipeline

`01` → `02` (array 1–22) → `03` → `04` → `05`

| Script | Description |
|---|---|
| `01_prep_models.R` | Consolidate ROSMAP EN coefficients + norm stats → `models_norms.rds` |
| `02_predict_chr.R` | **Query UKB by hg19 position** (via `00_liftover/results/model_snps_hg19.rds`), extract dosages (bgenix + plink2), two-allele harmonize, standardize with ROSMAP norms, predict 5hmC per chromosome. Also writes `chr%02d_snps_used.txt`. |
| `03_combine_pred.R` | Assemble per-chromosome prediction matrices → `predicted_5hmc.rds` |
| `04_assoc.R` | Per-centre linear regression (BMI ~ predicted 5hmC + covariates), IVW meta-analysis across centres |
| `05_plots.R` | QQ, Manhattan, volcano, and forest plots |

## Key design choices

- **Genome build**: models are hg38, UKB is hg19. `02_predict_chr.R` consumes the hg38→hg19 map from `03UKB/00_liftover/` and queries UKB by hg19 position. Without this, the build mismatch silently produces near-empty/garbage predictions.
- **Genotype extraction**: bgenix extracts hg19 SNP positions from BGEN; plink2 exports A-transpose dosages for filtered samples
- **Standardization**: uses ROSMAP `col_mean`/`col_sd` (not recomputed from UKB), matching training scale
- **Allele harmonization (two-allele)**: model {effect, other} alleles vs UKB {COUNTED, ALT} — direct set-match, strand-complement match, or drop; dosage flipped (2 − d) when effect == ALT; palindromic (A/T, C/G) SNPs kept under direct-strand assumption and flagged in the map
- **Meta-analysis**: IVW fixed-effect across assessment centres (min N = 50 per centre)
- **Covariates**: sex, age, educ, PC1–10 (no PMI — living cohort)

## Inputs

| File | Source |
|---|---|
| EN models | `data/01_en_peaks/models/` (from 02b_EN_ROSMAP) |
| Norm stats | `data/01_en_peaks/batches/` |
| hg19 SNP map | `03UKB/00_liftover/results/model_snps_hg19.rds` (built by `00_liftover/01_build_snp_map.R`) |
| UKB BGEN | `<UKB_IMPUTED_DIR>/ukb_imp_chr{N}_v3.bgen` |
| UKB sample file | `<UKB_SAMPLE_DIR>/ukb<UKB_APP_ID>_imp_chr{N}_v3_s<UKB_SAMPLE_N>.sample` |
| Covariates + BMI | `03UKB/01_prepare_data/results/covariates.txt` |

## Outputs

```
results/
  models_norms.rds
  chr01_pred.rds ... chr22_pred.rds
  chr01_snps_used.txt ... chr22_snps_used.txt   # SNPs actually used (for coverage QC)
  predicted_5hmc.rds
  assoc_bmi.tsv              # meta-analysis results
  assoc_bmi_per_centre.tsv   # per-centre regression results
  significance_summary.tsv
  plots/
    qq_bmi.pdf
    manhattan_bmi.pdf
    volcano_bmi.pdf
    forest_bmi.pdf
```

## Genomic-control correction (`07_gc_correction.R`)

Standalone sensitivity add-on (does **not** touch `04`/`05`). Applies classic
genomic control (Devlin & Roeder 1999) to the meta-analysis: deflates every test
statistic by λ,

```
χ²_gc = z_meta² / λ   (df = 1)   ⇔   z_gc = z_meta / √λ,  se_gc = se_meta·√λ  (β unchanged)
```

then recomputes p-values from the deflated χ² and re-applies FDR/Bonferroni. By
construction the post-correction λ = 1.

```bash
module load r/4.5.0
Rscript 07_gc_correction.R        # or: sbatch slurm_07.sh
```

Outputs:

| File | Contents |
|---|---|
| `results/gc_correction_summary.tsv` | λ before/after + peak counts, uncorrected vs GC (FDR & Bonferroni) |
| `results/assoc_bmi_gc.tsv` | per-peak: original + GC-corrected z/se/p/FDR/Bonferroni, gene-annotated, sorted by `p_gc` |
| `results/plots/qq_bmi_gc.pdf` | QQ overlay, uncorrected vs GC-corrected |

## Relevance check (`06_relevance.R`)

Benchmarks the Bonferroni-significant peaks against **GWAS-Catalog BMI loci** (trait
`body mass index` / EFO_0004340, GRCh38 — same build as the peak annotation).
Downloads the catalog once to `results/gwas_bmi_assoc.tsv`; writes three figures to
`results/plots/relevance/`:

| Fig | Shows |
|---|---|
| `fig1_distance_ecdf.png` | Distance from each peak to the nearest BMI GWAS SNP, Bonferroni vs non-significant peaks (Wilcoxon test). |
| `fig2_permutation.png` | % of the Bonferroni peaks within 100 kb of a BMI SNP vs. 20,000 random draws of the same number of non-significant tested peaks (fold, permutation p). |
| `fig3_named_peaks.png` | All Bonferroni peaks named, with whether the host gene is a reported BMI gene. |

Catalog gene lists are split only on `,` `;` ` - ` ` x ` (not on bare `x`/`X`/`-`, which would break names containing those characters).

```bash
module load r/4.5.0
Rscript 06_relevance.R
```

## How to run

```bash
sh submit_all.sh
```
