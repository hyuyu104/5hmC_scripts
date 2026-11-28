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

## Analysis

### Step 1: check overlap

### Step 2: predict 5hmC using trained model

### Step 3: test association between predicted 5hmC and phenotypes
