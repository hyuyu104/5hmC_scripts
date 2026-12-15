# 05_ukb400k — UK Biobank re-analysis in Europeans

Re-runs the UKB analyses (`02_bmi_assoc` BMI + `04_multi_trait` 9-trait panel). The design
follows the lab's UKB TWAS, **Rowland et al. 2022, Hum Mol Genet
31:2333 (PMC9307312)**, whose code is in `<ROWLAND2022_CODE_DIR>`.

**This is the primary UKB analysis.** `02_bmi_assoc` / `04_multi_trait` are kept only for the
old-vs-new comparison (`results/old_vs_new.tsv`) and because `03_ancestry` reuses their
predictions.

## What changed relative to 02_bmi_assoc / 04_multi_trait

| Issue (old run) | Now |
|---|---|
| Education from field 845 (age left education). UKB did not ask degree holders | Education from **field 6138** (qualifications), ISCED years (Okbay et al. 2016): degree 20, NVQ/HND/HNC 19, other professional 15, A levels 13, O levels/GCSE 10, CSE 10, none 7; prefer-not-to-answer → NA; highest of the instance-0 answers |
| Self-reported White (field 21000) | **Lab European definition**: k-means on the first four genetic PCs + self-report exclusions (`european_all` in Misa Graff's `UKBb_allcovar_geneticsample_02Feb2021.txt`), minus self-reported Mixed (21000 = 2xxx), as in Rowland's `01a_generate_exclusion_criteria.sh` |
| No withdrawal update | All `samples_to_exclude/*` lists removed |
| No INFO filter | Model SNP used only if UKB imputed record (`ukb_mfi_chr*_v3.txt`, matched on position + allele pair) has **INFO > 0.8 and MAF > 0.05** (Rowland: "Rsq > 0.8, MAF > 0.05") |
| No array covariate | **Genotyping array** (field 22000: batch < 0 = UK BiLEVE, else Axiom) |
| Covariates sex, age, educ, PC1–10; centre-stratified IVW meta | Covariates **age, age², sex, education, array, centre, PC1–10**; pooled analysis with centre as indicators |
| Relatives in, ignored | Relatives **kept**; relatedness + polygenic background handled by **REGENIE** (v4.1, module `regenie/4.1`) LOCO predictions |
| BMI raw kg/m²; other quantitative traits INT | **All quantitative traits** (incl. BMI): residualise on covariates → rank-INT of residuals (Rowland) |

Kept: sex concordance (f.31 = f.22001), trait definitions (`traits.tsv`, same as `04_multi_trait`),
permuted-height negative control, genomic-control sensitivity, GWAS-Catalog enrichment.

## Pipeline

`sh submit_all.sh` (all `--partition=spill`):

```
01 sample ──► 02 step-1 genotypes ──► 05 REGENIE step 1 (qt, bt) ─┐
         └─► 03 predict (chr 1-22) ──► 04 pgen ───────────────────┴─► 06 REGENIE step 2 ──► 07 summary, 08 enrichment, 09 BMI relevance
```

| Script | Does |
|---|---|
| `01_build_sample.R` (`slurm_01.sh`) | Sample QC, covariates, 9 phenotypes, REGENIE pheno/covar files. `results/sample_flow.tsv` has the counts |
| `02_make_step1_bed.sh` | Extract Rowland's 174,957 LD-pruned (r² < 0.1), MAF > 0.01 array SNPs for the analysis sample from the call files (`calls_bed`, application-specific `.fam`) → `results/step1_geno/ukb_step1` |
| `03_predict_chr.R` (`slurm_03.sh`, array 1–22) | Same scoring as `02_bmi_assoc/02_predict_chr.R` (hg19 query via `00_liftover`, two-allele harmonisation, ROSMAP standardisation) + INFO/MAF filter; SNP-chunked so 446k samples fit in memory. Writes `results/pred/chr*_{pred.rds,snp_qc.tsv,snp_info.tsv,snps_used.txt}` |
| `04_make_pgen.R` (`slurm_04.sh`) | Combine → `results/predicted_5hmc.rds`; encode each peak as a pseudo-variant, dosage = 2(x − min)/(max − min), in `results/pgen/pred5hmc.pgen` (as Rowland did for predicted expression); `dosage_scale.tsv` keeps min/max/SD |
| `05_regenie_step1.sh` (array: 1 = quantitative, 2 = binary) | Ridge-regression null model on the step-1 genotypes with the covariates |
| `06_regenie_step2.sh` (array: 1 = qt, 2 = bt; bt with approximate Firth for p < 0.01) | Test each pseudo-variant |
| `07_summary.R` (`slurm_07.sh` runs 07–09) | Effects per SD of predicted 5hmC, FDR / Bonferroni / GC, OLS sensitivity (no LOCO), pseudo-dosage direction check, old-vs-new comparison, INFO summary |
| `08_gwas_enrichment.R` | Copy of `04_multi_trait/05_gwas_enrichment.R` (GWAS-Catalog files reused from `04_multi_trait/results/gwas`) |
| `09_bmi_relevance.R` | Copy of `02_bmi_assoc/06_relevance.R` (+ `bmi_relevance_summary.tsv`) |

Column names in `results/assoc*/` keep the old `beta_meta / se_meta / z_meta / p_meta`
names so that the plotting scripts (`figures/part3/*.py`) work unchanged. Here they are REGENIE
step-2 estimates, not a meta-analysis. β is per SD of predicted 5hmC, in SD units of the
INT trait (quantitative) or log-OR (binary). z is derived from the REGENIE p-value (Firth-corrected for binary).

## Outputs (`results/`)

```
sample_flow.tsv, pheno_summary.tsv, covariates.tsv, phenos_raw.tsv, regenie_*.tsv
pred/chr*_pred.rds, chr*_snp_qc.tsv, chr*_snp_info.tsv;  predicted_5hmc.rds;  pgen/
regenie/step1_*, step2_*_<trait>.regenie
assoc/assoc_<trait>.tsv, assoc_all_traits.tsv, summary_traits.tsv, old_vs_new.tsv
snp_qc_summary.tsv, snp_info_quantiles.tsv
enrichment/{enrichment_summary,cross_trait_matrix,sig_peaks_annotated}.tsv (+ plots)
bmi_relevance_summary.tsv, plots/relevance/, plots/qq_traits.pdf, plots/old_vs_new_z.pdf
bmi_peaks_annotated.tsv   (written by figures/part3/01_prep_bmi_relevance.py)
```
