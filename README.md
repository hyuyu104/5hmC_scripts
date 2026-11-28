# 5hmC_scripts — analysis code

Analysis code for *Genetically regulated 5-hydroxymethylcytosine in the human brain and a
5hmC-wide association study of Alzheimer's disease* (citation to be added on publication).

The code does the following:

- Trains elastic-net models that predict brain 5hmC peaks from cis-SNPs (ROSMAP, N = 871).
- Applies the models to ADSP and UK Biobank genotypes.
- Builds summary-statistic (OTTERS) models for a 5hmC-wide association study (5WAS) of AD GWAS.

The trained models and a ready-to-use prediction CLI are in the companion repository
**5hmC_models**. You do not need this repository just to apply the models.

---

## Repository layout

Each task has its own folder with numbered scripts (`01_*.R`, `02_*.sh`, …), SLURM wrappers
(`slurm_*.sh`), one `submit_all.sh` that chains the steps with job dependencies, and a
`README.md` with inputs, outputs and method details.

| Folder | Content | Paper |
|---|---|---|
| **01ENModel/** | Individual-level 5hmC prediction models in ROSMAP | |
| `01_heritability` | GCTA GREML h² (genome, chromosome, local ±1 Mb) for all 189,308 peaks | Fig 1, S1 |
| `02a_EN_MAP` | EN trained in MAP and tested in held-out ROS (cross-study generalizability) | Supplement |
| `02b_EN_ROSMAP` | **Final models**: EN on all 871 participants, CV-R² ≥ 0.10 → 2,059 peaks | Fig 1 |
| `03_peak_list` | Points `<PROJECT_DIR>/data/01_en_peaks` at the chosen model set (02b) | |
| `04_verify_assoc` | Predicted vs observed 5hmC give the same associations with 10 AD phenotypes in ROSMAP | Fig 1D, S2 |
| `05_peak_annotation` | Genomic and chromatin-state context of the predictable peaks | Fig S1 |
| **02ADSP/** | Applying the models to ADSP WGS (individual level) | |
| `01_geno_overlap`, `02_pheno_assoc` | First two-step pipeline (superseded by `03`) | |
| `03_assoc_one_step` | Predict 5hmC per chromosome and associate with AD, Tau, pTau and cognition per cohort | Fig 3 |
| `04_assoc_together` | Pooled model with cohort as a covariate (sensitivity) | Supplement |
| `05_meta_analysis` | IVW meta-analysis across cohorts | Supplement |
| `06_exclude_rosmap` | Removes ROSMAP participants (labels + genetic identity) from ADSP; **analysis used in the manuscript** | Fig 3, Table 2 |
| **03UKB/** | Applying the models to UK Biobank (hg19 imputed v3) | |
| `00_liftover` | hg38→hg19 map of the model SNPs, with both alleles for harmonization | |
| `01_prepare_data` | UKB covariates and sample QC | |
| `02_bmi_assoc` | Predict 5hmC in UKB and test association with BMI | Fig 4 |
| `03_ancestry` | Ancestry analyses of predicted 5hmC | Supplement |
| `04_multi_trait` | 9-trait UKB panel + GWAS-locus enrichment | Fig S8 |
| **04SummStats/** | Summary-statistic models and 5WAS (OTTERS) | |
| `00_setup` | Install the OTTERS toolchain (PRS-CS, SDPR, lassosum) | |
| `01_qtl_sumstats` | Marginal cis-hmQTL summary statistics in ROSMAP | |
| `02_ld_reference` | LD panels (ROSMAP, 1000G EUR hg38) | |
| `03_train_otters` | Train OTTERS weights for the 2,059 peaks | |
| `04_benchmark` | OTTERS vs EN | Fig S3 |
| `05_gwas_harmonize` | Lift over and harmonize AD GWAS | |
| `06_twas` | 5WAS per GWAS × LD panel with ACAT-O combination | Fig 2 |
| `07_results` | Significant peaks, plots, cross-GWAS consistency, direction checks | Fig 2, S4–S5 |
| **05Supplementary/** | Secondary analyses | |
| `01_global_5hmC` | Global 5hmC vs AD (observed and predicted) | Fig S7 |
| `02_ad_direction` | Diagnoses why AD directions differ between the 5WAS and individual-level ADSP | Response to reviewers |
| `03_ad_gwas_overlap` | Sample overlap and genetic correlation among the AD GWAS (LDSC) | Response to reviewers |
| **figures/** | Python scripts for the manuscript figure panels (`part1`–`part3`, shared `style.py`) | all |

Figure numbers follow the current draft and may change in the published version.
The README in each folder gives the exact panel each script produces.

## Getting started

### 1. Configure paths

All site-specific paths have been replaced by placeholders such as `<PROJECT_DIR>`.
Fill in `config.env`, then run:

```bash
sh configure.sh            # replaces every <KEY> in the repository with its value
```

| Placeholder | What it points to |
|---|---|
| `<PROJECT_DIR>` | This repository on your cluster. Each task writes to `<task>/results/` |
| `<ROSMAP_DATA_DIR>` | ROSMAP inputs: `hmc_data_871.bed.gz` (5hmC peaks × samples), GRCh38 PLINK bfile `GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants`, `ROSMAP_871_clinical_pathological_vars.txt`, `end_sample_871_ID_info.txt` |
| `<ADSP_GENO_DIR>` | ADSP R4 WGS biallelic VCFs `gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06.biallelic.genotypes.chr{N}.ALL.vcf.bgz` |
| `<ADSP_PHENO_DIR>` | `ADSPCaseControlPhenotypes_DS_2022.08.18.v4_ALL.csv`, `ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv`, `ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv` |
| `<UKB_IMPUTED_DIR>`, `<UKB_SAMPLE_DIR>` | UKB imputed v3 `ukb_imp_chr{N}_v3.bgen` (+ `.bgi`) and `.sample` files |
| `<UKB_PHENO_DIR>`, `<UKB_BMI_DIR>` | UKB phenotype basket and derived BMI table |
| `<UKB_APP_ID>`, `<UKB_SAMPLE_N>` | Your UKB application ID and `.sample` file sample count (`ukb<APP>_imp_chr{N}_v3_s<N>.sample`) |
| `<UKB_BASKET_GENETIC>`, `<UKB_BASKET_BASELINE>`, `<UKB_BASKET_TRAITS>` | Your UKB basket file stems (`<stem>.tab`); required field IDs are listed in `config.env` |
| `<KG_DIR>` | 1000 Genomes NYGC high-coverage GRCh38 + phase 3 EUR sample list |
| `<LDSC_REF_DIR>` | LDSC `eur_w_ld_chr/` and `w_hm3.snplist` |
| `<GWAS_DIR>` | AD GWAS summary statistics (GWAS Catalog downloads, one folder per study) |
| `<SCRATCH_DIR>` | Scratch space for large intermediates |
| `<LEGACY_EN_DIR>`, `<LOCAL_PROJECT_DIR>` | Only mentioned in README notes |
| `<USER>`, `<HPC_HOST>`, `<EMAIL>` | Cluster login and SLURM notification address |

Some scripts also read small inputs from `<PROJECT_DIR>/data/`:

- `data/ROSMAP/hmc_gene_annotation.txt`: peak coordinates (hg38) + nearest gene.
- `data/ROSMAP/ROSMAP_ad_nia_aa_tangsqrt_837.txt`: ROSMAP AD phenotypes.
- `data/01_en_peaks/`: created by `01ENModel/03_peak_list/03_decide_peaks.sh`.

### 2. Software

The pipeline was developed on a SLURM cluster with:

- R 4.5.0: `data.table`, `glmnet`, `ggplot2`, `patchwork`, `ggrepel`, `ggpointdensity`, `dplyr`/`tidyverse`, `GenomicRanges`, `rtracklayer`, `GenomicFeatures`/`txdbmaker`, `Biostrings`, `BSgenome.Hsapiens.UCSC.hg38`, `gt`
- PLINK 1.90b6.21 and PLINK 2.00
- GCTA 1.94
- bcftools 1.23
- bgenix
- Python 3.12 (`numpy`, `pandas`, `matplotlib`, `seaborn`, `scipy`)
- OTTERS: installed by `04SummStats/00_setup/01_install_tools.sh`
- LDSC 1.0.1

The `module load` lines in the SLURM wrappers name the exact versions. Change them for your system.

### 3. Run order

```text
01ENModel/01_heritability ─┐
01ENModel/02b_EN_ROSMAP ───┼─> 01ENModel/03_peak_list ─┬─> 01ENModel/04_verify_assoc, 05_peak_annotation
01ENModel/02a_EN_MAP ──────┘                           ├─> 02ADSP/03_assoc_one_step ─> 02ADSP/06_exclude_rosmap (+ 04, 05)
                                                       ├─> 03UKB/00_liftover ─> 01_prepare_data ─> 02_bmi_assoc ─> 03_ancestry, 04_multi_trait
                                                       └─> 04SummStats/00 ─> 01 ─> 02 ─> 03 ─> 04 ; 05 ─> 06 ─> 07
05Supplementary/*, figures/* : after the analyses they summarize
```

Typical use: `cd <folder> && sh submit_all.sh`. Each folder's README lists the exact steps.
Array jobs use `--partition=spill`. Change partitions and resources for your cluster.

## Data availability

The raw data are under controlled access and are **not** included:

- **ROSMAP** 5hmC and genotypes: AD Knowledge Portal (Synapse), under a data use agreement.
- **ADSP** WGS and phenotypes: NIAGADS Data Sharing Service.
- **UK Biobank**: approved application.
- **AD GWAS summary statistics**: GWAS Catalog. Accessions are listed in `04SummStats/05_gwas_harmonize/README.md`.

**No individual-level data are in this repository**, from any cohort, and the repository contains no
synthetic data. It holds only code, documentation, public UK Biobank Showcase field IDs, and
aggregate results (counts, effect sizes, p-values) also reported in the paper. Example file
layouts in the READMEs show column headers only. Results files, logs, genotype/phenotype
files and tables are excluded by `.gitignore`. Each release is checked before publishing
with UK Biobank's Git Audit Tool and an ID-pattern scan (UKB 7-digit participant IDs, ADSP
and ROSMAP subject IDs).

## Notes

- Genome builds: ROSMAP genotypes, peaks and models are **GRCh38**. UKB imputed v3 is
  **GRCh37**: model SNPs are lifted to hg19 (`03UKB/00_liftover`); the UKB data are not lifted.
- Per-folder READMEs were written during development. They keep notes on design decisions,
  superseded runs and intermediate results, which helps with reproducibility. They may mention
  job IDs and dates that apply only to the original run.

## License

MIT (see `LICENSE`).
