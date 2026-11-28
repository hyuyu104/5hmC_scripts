# 03_ancestry

Ancestry analysis of imputed 5hmC in UKB. Two questions:

1. **Cross-ancestry replication (Q1)** — Do the associations between imputed 5hmC and
   factors (**BMI, age**) look similar across ancestry clusters, or are they
   ancestry-specific?
2. **Continuous ancestry → imputed 5hmC (Q2)** — Does genetic ancestry (genetic PCs)
   associate with imputed 5hmC levels, and how strongly?

Builds directly on `02_bmi_assoc`: reuses its ROSMAP EN models, hg19 SNP map, and the
already-computed European predictions. The one new heavy step is predicting 5hmC for the
non-European individuals that `02` never scored.

## Important caveat: imputed 5hmC is a pure genetic score

Predicted 5hmC = intercept + Σ (EN coefficient × standardized dosage). It is a deterministic
function of genotype only. Therefore:

- Its association with genetic ancestry (Q2) reflects **allele-frequency / LD differences by
  construction** — a genetic phenomenon, **not** SDOH/environmental confounding. Environmental
  confounding of 5hmC with ancestry would only be visible in **measured** 5hmC, which UKB does
  not have. Q2 quantifies the genetic-ancestry signal baked into imputed 5hmC — a portability
  caution for cross-ancestry TWAS. `05` includes a `+sex+educ+centre` sensitivity model to make
  this concrete: the PC signal is essentially unchanged.
- Because imputed levels differ systematically by ancestry (Q2), the factor associations (Q1)
  are run **within** clusters with PC adjustment, and compared across clusters rather than pooled.

## Ancestry clusters (self-reported ethnicity, field 21000)

| Cluster | UKB 21000 codes |
|---|---|
| `European` | 1, 1001, 1002, 1003 |
| `SouthAsian` | 3, 3001, 3002, 3003 |
| `African` | 4, 4001, 4002, 4003 |
| `EastAsian` | 5 |

Mixed (2xxx), Other (6), and prefer-not/unknown are dropped. European is subsampled to ~50k
(random, `set.seed(1)`) to keep clusters less lopsided and memory low; non-European groups are
each a few thousand.

## Pipeline

`01` → `02` (array 1–22) → `03` → {`04`, `05`} → `06`

| Script | Description |
|---|---|
| `01_prepare_ancestry.R` | All-ancestry covariate table with `anc_group` from field 21000 (no white filter). Sex-concordance + core-covariate complete-cases; BMI kept even if missing (dropped per-factor). → `ancestry_covariates.txt` |
| `02_predict_nonwhite_chr.R` | Copy of `02_bmi_assoc/02_predict_chr.R` restricted to **non-European** samples; predicts 5hmC per chr → `chrNN_pred_nonwhite.rds`. Reuses `models_norms.rds` and the hg19 map. |
| `03_combine_pred.R` | Combine non-European chr matrices + a random 50k European subsample from `02_bmi_assoc/results/predicted_5hmc.rds` → `predicted_5hmc_anc.rds` |
| `04_assoc_by_cluster.R` | **Q1**: per cluster × factor × peak, `lm(factor ~ pred_hmc + sex + educ + PC1-10 + centre [+ age])`; cross-cluster effect-size concordance vs European |
| `05_assoc_continuous_ancestry.R` | **Q2**: per peak `lm(pred_hmc ~ PC1-10)` → F-test p + R²; `+sex+educ+centre` sensitivity |
| `06_plots.R` | Effect-size scatter (European vs each cluster), concordance bar, R² histogram, ancestry-association rank plot, top-peak boxplot by cluster |

## Inputs

| File | Source |
|---|---|
| EN models / norms | `03UKB/02_bmi_assoc/results/models_norms.rds` (reused) |
| European predictions | `03UKB/02_bmi_assoc/results/predicted_5hmc.rds` (reused, subsampled) |
| hg19 SNP map | `03UKB/00_liftover/results/model_snps_hg19.rds` |
| UKB phenotypes | `<UKB_PHENO_DIR>/<UKB_BASKET_BASELINE>.tab`, `<UKB_BASKET_GENETIC>.tab` |
| UKB BGEN | `<UKB_IMPUTED_DIR>/ukb_imp_chr{N}_v3.bgen` |
| UKB sample files | `<UKB_SAMPLE_DIR>/ukb<UKB_APP_ID>_imp_chr{N}_v3_s<UKB_SAMPLE_N>.sample` |
| Peak annotation | `data/ROSMAP/hmc_gene_annotation.txt` |

## Outputs

```
results/
  ancestry_covariates.txt        # eid, anc_group, bmi, sex, age, educ, PC1-10, centre
  chr01_pred_nonwhite.rds ... chr22_pred_nonwhite.rds
  predicted_5hmc_anc.rds         # list(pred = peaks x ~130k eid, peak_ids, sample_ids)
  assoc_by_cluster.tsv           # Q1: peak_id, anc_group, factor, beta, se, t, p, n
  cluster_concordance.tsv        # Q1: pearson/spearman/sign concordance vs European, replication rate
  ancestry_continuous.tsv        # Q2: peak_id, n, r2_pc, f_stat, f_p, r2_sens, beta_PC1-5
  plots/
    effect_size_scatter.pdf      # Q1
    concordance_bar.pdf          # Q1
    ancestry_r2_hist.pdf         # Q2
    ancestry_assoc_rank.pdf      # Q2
    top_peak_by_cluster.pdf      # Q2 illustration
```

## Key design choices

- **Reuse, don't recompute** European predictions (pure genotype score → identical to `02`).
- **Self-reported clusters** (transparent, no clustering step); European subsampled to ~50k.
- **Pooled within-cluster regression** (not per-centre IVW) so small clusters are handled
  uniformly; `centre` kept as a covariate. Min cluster N = 200 to fit a peak.
- **Runtime**: only `02` is heavy (~80k samples, array 1–22 on `--partition=spill`), smaller
  than the 308k European run already completed in `02_bmi_assoc`. End-to-end well under 6 h.

## How to run

```bash
sh submit_all.sh
```

Requires `02_bmi_assoc` to have finished (its `models_norms.rds` and `predicted_5hmc.rds`
are inputs here).
