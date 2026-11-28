# 02ADSP/01_geno_overlap

Goal: determine genotype overlap between ROSMAP elastic net model SNPs and the ADSP WGS VCF, check REF/ALT orientation, and extract pre-processed dosage matrices for white ADSP subjects (PHC_Race == 5).

## Workflow

| Script | SLURM wrapper | Description |
|---|---|---|
| `00_white_samples.R` | `slurm_00.sh` | Filter ADSP phenotype to white subjects (PHC_Race == 5) |
| `01_check_overlap.R` | `slurm_01.sh` | Check presence of each model SNP in ADSP VCF (site info only) |
| `02_summarize.R` | `slurm_02.sh` | Compute per-peak missing proportions; plot histogram |
| `03_check_orientation.R` | `slurm_03.sh` | Classify REF/ALT orientation for VCF-present SNPs |
| `04_extract_dosage.R` | `slurm_04.sh` (array 1–22) | Extract GT for white samples, apply flip, save dosage RDS |

Run the full pipeline: `bash submit_all.sh`

## Input data

| Description | Path |
|---|---|
| EN model TSVs | `<PROJECT_DIR>/data/01_en_peaks/models/` |
| Selected peaks list | `<PROJECT_DIR>/data/01_en_peaks/selected_peaks.tsv` |
| ADSP VCF (chr1–22) | `<ADSP_GENO_DIR>/gcad.qc.compact_filtered.r4.wgs.36361.GATK.2023.06.06.biallelic.genotypes.chr{N}.ALL.vcf.bgz` |
| ADSP phenotype | `<ADSP_PHENO_DIR>/ADSP-PHC-FluidBiomarker_DS_2024.12.16.v2_ALL.csv` |

Note: chr19 VCF filename has `.v2.` before `biallelic`; handled in all scripts.

## Output files

| File | Description |
|---|---|
| `results/white_samples.tsv` | SUBJID and Study for white ADSP subjects |
| `results/model_snps_per_peak.tsv` | One row per peak-SNP pair (peak_id, feature, CHROM_int, POS, effect_allele) |
| `results/snp_overlap.tsv` | Per-unique-SNP presence/absence in ADSP VCF, with VCF_REF/VCF_ALT |
| `results/peak_overlap_summary.tsv` | Per-peak: n_in_model, n_in_vcf, prop_missing |
| `results/overlap_summary.txt` | Overall summary statistics |
| `results/missing_prop_hist.pdf` | Histogram of per-peak missing proportions |
| `results/orientation_check.tsv` | REF/ALT orientation for VCF-present SNPs |
| `results/dosage/chr{N}_dosage.rds` | Dosage matrices for downstream prediction |

### Dosage RDS structure

```r
list(
  dosage    = matrix(integer, nrow = n_snps, ncol = n_white_samples,
                     dimnames = list(feature_names, subjids)),
  snp_info  = data.table(feature, CHROM, POS, REF, ALT, flip_applied),
  peak_stats = data.table(peak_id, n_in_model, n_in_vcf, n_flipped,
                          n_allele_mismatch, prop_missing)
)
```

## Key technical notes

- **Variant ID matching**: model feature `CHR:POS_ALLELE` (e.g., `19:60165_A`) is matched to VCF by bare integer CHR and integer POS. The `chr` prefix and `_ALLELE` suffix are stripped before matching.
- **Dosage orientation**: ADSP VCF GT counts ALT alleles. When the model's effect allele equals VCF REF (not ALT), dosage is flipped (`2 - raw`). The saved dosage is always oriented toward the effect allele.
- **Sample ID truncation**: VCF sample IDs (format `X-XXX-XX000000-BL-...`) are truncated to the first 3 hyphen-separated fields (`X-XXX-XX000000`) to match phenotype `SUBJID`. Matrix column names use the truncated form.
- **prop_missing**: `(n_in_model - n_in_vcf) / n_in_model` (VCF-absent SNPs only). SNPs with allele mismatch are tracked separately in `n_allele_mismatch` and excluded from the dosage matrix but are not counted as "missing."
- **Strand-ambiguous SNPs** (A/T or C/G pairs): flagged in `orientation_check.tsv` as `strand_ambiguous = TRUE` but not excluded. Use caution in downstream analyses.
- **Peak filtering for prediction**: peaks with `prop_missing > 0.5` or `n_in_vcf <= 1` may give unreliable predictions.
