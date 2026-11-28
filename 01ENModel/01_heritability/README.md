# 01_heritability

SNP heritability estimation for all 189,308 5hmC peaks in ROSMAP (871 samples) using GCTA GREML. Three heritability scopes are estimated per peak: genome-wide, chromosome-wide, and local (±1 Mb window). 5hmC peaks are first regressed with respect to msex, educ, age_at_death, and pmi within each study, and the residuals are used for heritability estimation.

## Workflow overview

| Step | Script | Description |
|------|--------|-------------|
| 01 | `01_prepare_pheno_all.R` | Residualize 5hmC values against covariates (sex, education, age at death, PMI) within study; write per-peak GCTA phenotype files (`.phe`) and `results/peak_list_all.tsv` |
| 02 | `02_make_genome_grm.sh` | Build genome-wide GRM (`results/grm/genome.*`) |
| 03 | `03_make_chr_grm.sh` | Build per-chromosome GRMs (`results/grm/chr{1-22}.*`), SLURM array job |
| 04 | `04_herit_genome_all.sh` | GREML with genome-wide GRM for each peak → `results/herit/genome_all/` |
| 05 | `05_herit_chr_all.sh` | GREML with chromosome GRM for each peak → `results/herit/chr_all/` |
| 06 | `06_herit_local_all.sh` | Extract local ±1 Mb SNPs, build local GRM on-the-fly, run GREML → `results/herit/local_all/` |
| 07 | `07_combine_all.R` | Parse all `.hsq` files; assemble `results/summary/heritability_all_results.tsv` |

## Submission

`submit_all.sh` is the main orchestrator. It handles GRM dependencies, batches all 189,308 peaks into chunks of 1,000 (the HPC cluster MaxArraySize limit), and chains the combine step via `afterok`/`afterany` dependencies.

```bash
bash submit_all.sh
```

`resubmit_missed.sh` resubmits failed step-06 (local) batches at specific offsets and re-chains the combine job.

Each `slurm_0*.sh` file is the SBATCH wrapper for the corresponding numbered script.

## Inputs

| File | Description |
|------|-------------|
| `hmc_data_871.bed.gz` | 5hmC peak-level data, 871 samples |
| `ROSMAP_871_clinical_pathological_vars.txt` | Clinical covariates |
| `end_sample_871_ID_info.txt` | SpecimenID ↔ projid map |
| `hmc_gene_annotation.txt` | Peak coordinates and gene annotation |
| `GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants` | QC'd PLINK genotype (GRCh38) |

## Outputs

```
results/
├── peak_list_all.tsv              # Ordered list of all peaks with coordinates
├── pheno_all/                     # Per-peak GCTA phenotype files ({peak_id}.phe)
├── grm/                           # GRM binaries (genome.*, chr1.* … chr22.*)
├── herit/
│   ├── genome_all/                # Per-peak .hsq from genome-wide GREML
│   ├── chr_all/                   # Per-peak .hsq from chromosome GREML
│   └── local_all/                 # Per-peak .hsq from local ±1 Mb GREML
└── summary/
    └── heritability_all_results.tsv  # Combined h2, SE, N, convergence flag per peak × scope
```

## Notes

- Peaks with fewer than 10 SNPs in the local ±1 Mb window are skipped in step 06.
- GCTA REML uses `--reml-no-constrain`; non-convergence is logged as a warning and the peak is marked `converged = FALSE` in the summary.
- Steps 04–06 support resuming: jobs skip peaks whose `.hsq` already exists.
