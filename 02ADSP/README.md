# Association between 5hmC and phenotypes in ADSP data

Goal: test the association between predicted 5hmC and phenotypes (case/control: AD; neuropathological: Tau_RAW and pTau_RAW; cognitive: PHC_EXF, PHC_LAN, PHC_MEM).

Local directory for scripts: `<LOCAL_PROJECT_DIR>/01ADSP/01_pheno_assoc`

Directory on server: `<USER>@<HPC_HOST>:<PROJECT_DIR>/01ADSP/01_pheno_assoc`

## Input data

1. Trained elastic net models (one file for each filtered 5hmC site): 
	- `<PROJECT_DIR>/data/01_en_peaks/models/CXXPXXXXXX_elastic_net_model.tsv` (trained elastic net model)
	```tsv
	peak_id	feature	coefficient	alpha	lambda	mean_cv_R2	n_selected	cv_folds	model_component
	C01P000022	(Intercept)	-0.00221373692569802	0.5	0.21229721823501	0.0100901953080103	1	5	intercept
	C01P000022	1:1065530_T	0.00449490911674409	0.5	0.21229721823501	0.0100901953080103	1	5	snp
	```
	- `<PROJECT_DIR>/data/01_en_peaks/batches` (training data genotype mean and sd by SLURM batch)
	```r
	> peak_norm <- readRDS("<PROJECT_DIR>/data/01_en_peaks/batches/batch0001_norm.rds")
	> str(peak_norm)
	List of 42
	 $ C01P000005:Classes ‘data.table’ and 'data.frame':    6 obs. of  4 variables:
	  ..$ peak_id : chr [1:6] "C01P000005" "C01P000005" "C01P000005" "C01P000005" ...
	  ..$ feature : chr [1:6] "1:1065530_T" "1:1130649_A" "1:1188963_T" "1:1190394_G" ...
	  ..$ col_mean: num [1:6] 0.241 0.139 0.103 0.103 0.103 ...
	  ..$ col_sd  : num [1:6] 0.46 0.349 0.319 0.319 0.319 ...
	  ..- attr(*, ".internal.selfref")=<externalptr> 
	 $ C01P000013:Classes ‘data.table’ and 'data.frame':    1 obs. of  4 variables:
	  ..$ peak_id : chr "C01P000013"
	  ..$ feature : chr "1:588599_G"
	  ..$ col_mean: num 0.347
	  ..$ col_sd  : num 0.486
	  ..- attr(*, ".internal.selfref")=<externalptr> 
	```
2. ADSP population genotype: `<USER>@<HPC_HOST>:<ADSP_GENO_DIR>/` with file names:
`gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06.biallelic.genotypes.chr{1..18,20..22}.ALL.vcf.bgz` and `gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06.v2.biallelic.genotypes.chr19.ALL.vcf.bgz`. Example:
```sh
$ bcftools view -H <ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06.v2.biallelic.genotypes.chr19.ALL.vcf.bgz | head -n 1
chr19	60165	.	G	A	112.2	VQSRTrancheSNP99.80to99.90	AC=0;AN=0;BaseQRankSum=-0.431;DP=3504;ExcessHet=3.0103;FS=0;InbreedingCoeff=-0.1214;MLEAC=24;MLEAF=0.003918;MQ=30.56;MQRankSum=-0.967;QD=25.36;ReadPosRankSum=0.967;SOR=1.179;VQSLOD=-22.09;culprit=DP;VFLAGS_One_subgroup=1,2,3,4;VariantType=SNV	GT	...
```   (per-sample genotype columns omitted)
Note: sample IDs look like `<prefix>-<cohort>-<subject>-<suffix...>` (e.g. `X-XXX-XX000000-BL-...`), and variant IDs are chr19:60165-60165 while EN model has 19:60165-60165
3. ADSP phenotypes (Tau and pTau): <ADSP_PHENO_DIR>/ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv with content like
```csv
Study,SUBJID,PHC_Visit,PHC_Age_Biomarker,PHC_Age_Cognition,PHC_Diagnosis,PHC_Sex,PHC_Race,PHC_Ethnicity,PHC_Education,AB42_RAW,PHC_AB42,Tau_RAW,PHC_Tau,pTau_RAW,PHC_pTau,AT_class,Platform,PHC_SCeNS_AB42_Score,PHC_SCeNS_pTau_Score
```
(header only; one row per subject × visit, `SUBJID` like `X-XXXX-XX000000`)
Note: 2 and 3 IDs don't match. Need to truncate the IDs from 2.
4. ADSP phenotypes (binary case/control): <ADSP_PHENO_DIR>/ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv with content like
```csv
update,SUBJID,Cohort,Sex,PrevAD,IncAD,Age,Age_baseline,APOE_reported,APOE_WGS,AUTOPSY,Braak,Race,Ethnicity,Selection,AD,Comments,Duplicate_SUBJID,Flag,Latest_Update_Version,Base_PrevAD,Base_IncAD,Base_Age,Base_AUTOPSY,Base_Braak,Base_AD,Base_Version,Update_Baseline,Update_Latest,Update_ADstatus,Correction
```
(header only; one row per subject)
A data dictionary is available on local machine: <LOCAL_PROJECT_DIR>/adsp/ADSPCaseControlPhenotypes_DD_2022.08.18.v2.xlsx.
5. ADSP phenotypes (cognition): <ADSP_PHENO_DIR>/ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv with contents like
```csv
Study,SUBJID,PHC_Visit,PHC_Age_Cognition,PHC_Diagnosis,PHC_Sex,PHC_Race,PHC_Ethnicity,PHC_Education,PHC_MEM,PHC_MEM_SE,PHC_MEM_PreciseFilter,PHC_EXF,PHC_EXF_SE,PHC_EXF_PreciseFilter,PHC_LAN,PHC_LAN_SE,PHC_LAN_PreciseFilter,PHC_VSP,PHC_VSP_SE,PHC_VSP_PreciseFilter
```
(header only; one row per subject × visit)
Most relevant: PHC_MEM, PHC_LAN, and PHC_EXF. Use the last visit, i.e., PHC_Visit == max(PHC_Visit) for each subject.

## Analysis

### Step 1: check overlap

Check what proportion of variants in models are present in ADSP cohort.
1. Report the overall proportion
2. Report the proportion for each 5mhC site
3. Plot a histogram of missing proportion

Note:
1. ADSP genotype variant IDs are chr19:60165-60165 while EN model has 19:60165-60165

### Step 2: predict 5hmC using trained model

**Population:** analysis is restricted to white subjects (PHC_Race == 5). `00_get_white_samples.R` builds the sample list; all downstream steps use it.

For each peak:
1. Impute missing dosages using MAP col_mean
2. Standardize dosages using MAP col_mean and col_sd to match EN training
3. Predict the 5hmC peak level

Note: 
1. The model feature encodes the effect allele as `CHR:POS_ALLELE`. ADSP VCF dosages count ALT alleles. When the model's allele matches VCF REF (not ALT), the dosage must be flipped: `dosage_flipped = 2 - dosage_raw`. Matching by CHR:POS only (step 1) is correct; allele orientation must then be resolved per SNP.
2. Skip peaks with <= 1 SNP available.

### Step 3: test association between predicted 5hmC and phenotypes

For each phenotype (six in total), do the following:
1. Stratify by `Study`
2. For each stratum, fit phenotype ~ 5hmC + PHC_Age_Biomarker + PHC_Sex + PHC_Education, test for the significance of 5hmC
3. Meta-analysis to combine the test results from all studies


