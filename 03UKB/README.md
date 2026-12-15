# Association between 5hmC and phenotypes in UKBiobank

We have trained elastic net models to predict 5hmC level from genotype. We want to apply the model to UKB and see if any predicted 5hmC peaks are correlated with UKB phenotypes.

## Input data

1. UKB imputed genotype data: `<UKB_IMPUTED_DIR>/ukb_imp_chr{1-22}_v3.bgen` and `<UKB_IMPUTED_DIR>/ukb_imp_chr{1-22}_v3.bgen.bgi`. The variant IDs are like:
```sh
alternate_ids	rsid	chromosome	position	number_of_alleles	first_allele	alternative_alleles
1:10177_A_AC	rs367896724	01	10177	2	A	AC
1:10235_T_TA	rs540431307	01	10235	2	T	TA
1:10352_T_TA	rs201106462	01	10352	2	T	TA
```
2. UKB BMI data: `<UKB_BMI_DIR>/UKB_all_BMI.txt`
Tab-separated, two columns: `eid` (UKB participant ID) and `BMI` (kg/m², field 21001). No example rows are shown, so that no participant-level values appear in the docs.

## Analysis subfolders

| Folder | Content |
|---|---|
| `00_liftover` | hg38 → hg19 map of the 71,899 model predictor SNPs (`model_snps_hg19.rds`) |
| `01_prepare_data` | Old sample/covariates: self-reported White, education from field 845. **Superseded** by `05_ukb400k` |
| `02_bmi_assoc` | Old BMI analysis (centre-stratified OLS + IVW). Superseded; kept for `old_vs_new.tsv` and its `models_norms.rds` (reused by `05_ukb400k`) |
| `03_ancestry` | Ancestry analysis (reuses the `02_bmi_assoc` predictions) |
| `04_multi_trait` | Old 9-trait panel. Superseded; `traits.tsv` and the GWAS Catalog downloads (`results/gwas`) are reused by `05_ukb400k` |
| **`05_ukb400k`** | **Primary UKB analysis**: Rowland et al. 2022 design. Lab European sample, education from field 6138, predictors with INFO > 0.8 and MAF > 0.05, array covariate, REGENIE. BMI and the 9-trait panel, enrichment, BMI relevance. See its README |
