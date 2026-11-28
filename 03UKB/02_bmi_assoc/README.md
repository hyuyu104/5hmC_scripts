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

## Known limitation: test-statistic inflation (λ_GC ≈ 2.33)

The BMI meta-analysis shows genomic inflation **λ_GC = 2.33** (median p ≈ 0.30; 21% of peaks at p<0.05; 161 FDR<0.05, 50 Bonferroni<0.05 of 2,057 peaks).

**This is largely expected, not a pipeline bug:**
- The *same* 2,059 models give λ_GC ≈ 0.99–1.14 in `02ADSP` (smaller N). The inflation appears only at UKB's N≈308,884.
- λ_GC scales with sample size under polygenicity (Yang et al. 2011). Predicted 5hmC are genetic scores that tag BMI-relevant variation; at this N, genuine polygenic overlap drives λ up. The z-distribution is centered at 0 (median 0.028) with inflated variance — the signature of polygenic signal, not a centered shift or coding error.
- The earlier (pre-liftover) hg38-query path matched almost no SNPs, so predictions were near-empty and λ≈1; the correct hg19 predictions now carry real signal, which is why association appears. Prediction error would attenuate toward the null, not inflate.

**Fixable artifactual component (NOT yet applied — see decision below):** `01_extract_covariates.R` filters self-reported white ancestry + sex concordance + complete cases, but does **not** (a) remove related individuals, (b) restrict to genetic white-British (field 22006), or (c) drop sample-QC outliers (field 22027). Adding these would lower λ somewhat (a real polygenic component would remain). Optionally use 20 PCs.

**Decision (2026-06-09):** staying with the current version for now. The above is documented so the inflation is understood and revisitable. To tighten later: add relatedness removal + genetic-WB + 22027 exclusions in `01_extract_covariates.R`, rerun `04_assoc.R`, and recompute λ.

### Genomic-control correction (`07_gc_correction.R`)

Standalone sensitivity add-on (does **not** touch `04`/`05`). Applies classic
genomic control (Devlin & Roeder 1999) to the meta-analysis: deflates every test
statistic by λ,

```
χ²_gc = z_meta² / λ   (df = 1)   ⇔   z_gc = z_meta / √λ,  se_gc = se_meta·√λ  (β unchanged)
```

then recomputes p-values from the deflated χ² and re-applies FDR/Bonferroni. By
construction the post-correction λ = 1. This is a conservative floor: it assumes
*all* inflation is confounding, so surviving peaks are the ones robust even if
none of the λ is real polygenic signal (the relevance check in `06` argues much
of it is).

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

## Relevance check — are the 50 Bonferroni peaks real? (`06_relevance.R`)

Benchmarks the significant peaks against **GWAS-Catalog BMI loci** (trait
`body mass index` / EFO_0004340, GRCh38 — same build as the peak annotation) to
show they are biological signal, not λ-inflation noise. Downloads the catalog
once to `results/gwas_bmi_assoc.tsv`; writes three figures to
`results/plots/relevance/`:

| Fig | Shows |
|---|---|
| `fig1_distance_ecdf.png` | Distance from each peak to the nearest BMI GWAS SNP. Bonferroni peaks: **median 12 kb, 90% within 100 kb, 100% within 1 Mb**; non-sig: median 347 kb. Wilcoxon p < 2.2e-16. |
| `fig2_permutation.png` | % of the 50 peaks within 100 kb of a BMI SNP (90%) vs. 20,000 random draws of 50 non-sig tested peaks → **4.4-fold, p < 5e-5**. |
| `fig3_named_peaks.png` | All 50 peaks named. **76% (38/50)** of host genes are reported BMI genes (vs 27% of NS peaks; FDR-only 50%), incl. **CADM2 (×3), TMEM106B (×2), SLITRK6, POC5, STK33, DMXL2, NUP160**. |

Interpretation: predicted 5hmC are cis genetic scores (±1 Mb), so the strong
co-localisation with BMI GWAS loci is the mechanistically-expected signature of
peaks whose instruments tag genuine BMI variants — the same polygenic overlap
that drives the λ in the "known limitation" note above.

```bash
module load r/4.5.0
Rscript 06_relevance.R
```

Gene-match fix (2026-09-29): the Catalog gene lists were previously split on
bare `x`/`X`/`-`, which broke names containing those characters (DMXL2 →
DM/L2), giving 72% (36/50). Now split only on `,` `;` ` - ` ` x `; this recovers
DMXL2 and DTX2P1-UPK3BP1-PMS2P11 → 76%. fig1/fig2 are unaffected (distance-based).

## How to run

```bash
sh submit_all.sh
```
