# 00_liftover — Model SNP hg38→hg19 map + two-allele harmonization lookup

The 5hmC elastic-net models were trained on **ROSMAP genotypes in GRCh38/hg38**, but the
UK Biobank imputed v3 bgen data is **GRCh37/hg19**. Rather than lifting over the ~96M-variant
UKB dataset, we lift over only the **71,899 unique predictor SNPs** used across all 2,059 models,
and build a lookup that lets `03UKB/.../02_predict_chr.R` query UKB by hg19 position and harmonize
alleles correctly.

## Inputs

- Model coefficient TSVs: `data/01_en_peaks/models/*_elastic_net_model.tsv`
  (feature format `CHR:POS_ALLELE`, hg38; the allele is the effect/counted allele).
- Training PLINK bim (hg38, both alleles):
  `<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_..._remove_33_duplicated_variants.bim`
  (id = `chr:pos`, A1 = effect allele, A2 = other allele).
- UCSC chain: `results/hg38ToHg19.over.chain` (download below).

## Scripts

| Script | Purpose |
|--------|---------|
| `01_build_snp_map.R` | Union model SNPs → recover both alleles from training bim → liftOver hg38→hg19 (via R `rtracklayer`; the `liftOver` binary is broken on RHEL9, missing `libssl.so.10`) → save lookup. |
| `02_coverage_report.R` | After prediction, per-peak coverage: how many model SNPs were lifted and used in UKB, and what fraction of |coefficient| weight survived. Flags peaks with <50% weight retained. |
| `verify_bgi.py` | QC: sample lifted SNPs and confirm their hg19 positions/alleles exist in the UKB `.bgi`. |
| `slurm_01.sh`, `slurm_02.sh` | SLURM wrappers (`--partition=spill`). |

## Outputs (`results/`)

- `model_snps_hg19.rds` / `.tsv` — columns: `feature, chr, pos_hg38, pos_hg19, effect_allele, other_allele, palindromic`. **`feature` (hg38 string) stays the join key** to model coefficients and norm stats; only the UKB query position changes.
- `unmapped.txt` — features that did not lift over.
- `peak_coverage.tsv` — per-peak coverage QC.

## Run order

```bash
# one-time chain download (login node; compute nodes may lack internet)
curl -sL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz \
  -o results/hg38ToHg19.over.chain.gz && gunzip -f results/hg38ToHg19.over.chain.gz

sbatch slurm_01.sh                       # build model_snps_hg19.rds
python3 verify_bgi.py   # optional QC
# ... run prediction (03UKB/02_bmi_assoc) ...
sbatch slurm_02.sh                       # coverage report
```

## Results of the latest build

- Unique autosomal model SNPs: **71,899**; all found both alleles in the training bim; 10,011 palindromic (A/T or C/G).
- Lifted within same chromosome: **71,847 (99.93%)**; 49 unmapped, 3 cross-chromosome (dropped).
- UKB `.bgi` QC (300 sampled): 265 positions present, **264/265 (99.6%) allele-concordant** (direct or strand-complement). Position misses reflect imputation-panel differences (ROSMAP TOPMed-style vs UKB HRC/1000G), quantified per peak by `02_coverage_report.R`.

## Harmonization (applied in `02_predict_chr.R`)

For each UKB variant at the lifted hg19 position, with model alleles {effect, other} and UKB {COUNTED, ALT}:

- **Direct** match of the unordered allele set → keep; flip dosage (`2 − d`) iff effect == ALT.
- **Strand flip** (complemented set matches) → keep; resolve flip on complemented effect allele.
- **Palindromic** (A/T, C/G) → kept under direct-strand assumption, flagged for sensitivity analysis.
- **Unusable** (effect allele not among UKB alleles / no set match) → dropped.
