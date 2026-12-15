# 04_multi_trait

Extend the UKB BMI analysis (`02_bmi_assoc`) to a panel of traits. Reuses the existing
UKB predictions (`02_bmi_assoc/results/predicted_5hmc.rds`) and the same sample
(`01_prepare_data/results/covariates.txt`) and model.

Includes **GWAS-locus enrichment** (as in `02_bmi_assoc/06_relevance.R`), extended with a
**cross-trait specificity matrix** and a **permuted-null trait**.

## Trait panel (`traits.tsv`)

| trait | UKB field | type | transform | GWAS-Catalog set |
|---|---|---|---|---|
| bmi | 21001 | quant | none (kg/m²) | EFO_0004340 body mass index |
| height | 50 | quant | rank-INT | OBA_VT0001253 body height |
| ldl | 30780 | quant | rank-INT | EFO_0004611 LDL cholesterol |
| hba1c | 30750 | quant | rank-INT | EFO_0004541 HbA1c |
| crp | 30710 | quant | rank-INT | EFO_0004458 C-reactive protein |
| reaction_time | 20023 | quant | rank-INT | EFO_0008393 reaction time |
| ad_proxy | 20107/20110 (code 10) | binary | — | MONDO_0004975 Alzheimer disease |
| dementia | 42018 | binary | — | MONDO_0004975 Alzheimer disease |
| null_perm | INT height permuted within centre | quant | — | none (negative control) |

- **AD-by-proxy**: case = father or mother had AD/dementia (any instance); control = answered, no code 10.
- **Dementia**: algorithmic all-cause dementia, any date (incl. 1900-01-01 = date unknown); everyone else control.
- **bmi** is re-run through the new code as a reproducibility check against `02_bmi_assoc/results/assoc_bmi.tsv` (`results/bmi_check.tsv`).
- No medication adjustment (statins for LDL, diabetes drugs for HbA1c).
- Height's old term EFO_0004339 now returns 0 rows from the Catalog; use OBA_VT0001253.

## Model

Per assessment centre: `trait ~ pred_5hmC + sex + age + educ + PC1–10`, then IVW
fixed-effect meta (min N 50 per centre) — identical to `02_bmi_assoc/04_assoc.R`.
Quantitative: OLS, solved exactly via Frisch–Waugh–Lovell (residualise on the
covariate QR once per centre, vectorised over peaks; verified equal to `lm()`).
Binary: logistic (`glm.fit`), β = log-OR; centre skipped if < 10 cases.

## Pipeline

| Script | Description |
|---|---|
| `01_build_phenos.R` | Extract + define traits on the BMI sample → `results/phenos.tsv`, `pheno_summary.tsv` |
| `02_download_gwas.R` | GWAS-Catalog associations per ontology term → `results/gwas/gwas_<ID>.tsv` (**login node**, needs internet) |
| `03_assoc.R` | Array task = trait row: per-centre regression + IVW → `results/assoc/assoc_<trait>.tsv` (+ `_per_centre`) |
| `04_summary.R` | λ_GC, FDR/Bonferroni (raw + GC-deflated), BMI check, QQ / Manhattan / cross-trait z-correlation |
| `05_gwas_enrichment.R` | Own-trait GWAS enrichment (distance ECDF, % within 100 kb vs 10,000 NS-peak draws) + cross-trait specificity matrix |
| `06_summary_table.R` | gt summary table (N, λ, hits, enrichment) → `results/plots/summary_table.{pdf,html}`. **Run locally** (PDF needs Chrome via chromote; the HPC cluster has none): copy `summary_traits.tsv` + `enrichment/enrichment_summary.tsv`, then `Rscript 06_summary_table.R <results_dir>` |

```bash
sh submit_all.sh     # on the login node: runs 02, then sbatch 01 → 03 (array 1–9) → 04+05
```

## Enrichment design (`05`)

- Sig sets: Bonferroni, and FDR < 0.05 (includes Bonferroni); background = that trait's NS peaks.
- Statistic: % of peaks whose midpoint is ≤ 100 kb from a same-trait GWAS-Catalog SNP (GRCh38; all Catalog associations, as in the BMI `06`); fold = obs / mean(null); permutation p.
- **Specificity**: each trait's FDR peaks tested against every GWAS set.
- `n_apoe_region` flags AD/dementia peaks within APOE ±1 Mb.
- Host-gene "reported" match splits Catalog gene lists on `,` `;` ` - ` ` x ` only (same rule as `02_bmi_assoc/06_relevance.R`).

## Outputs

```
results/
  phenos.tsv, pheno_summary.tsv
  gwas/gwas_<ID>.tsv
  assoc/assoc_<trait>.tsv, assoc_<trait>_per_centre.tsv
  assoc_all_traits.tsv          # long, all traits, FDR/Bonf/GC, gene
  summary_traits.tsv            # N (phenotyped + analysed), cases, λ, #FDR, #Bonf (raw, GC)
  bmi_check.tsv
  plots/qq_traits.pdf, manhattan_traits.pdf, zcor_traits.pdf
  plots/summary_table.pdf, summary_table.html   # from 06 (rendered locally)
  enrichment/
    enrichment_summary.tsv, cross_trait_matrix.tsv, sig_peaks_annotated.tsv
    plots/ecdf_traits.png, enrichment_traits.png, cross_trait_heatmap.png
```
