# 04SummStats — OTTERS-based 5hmC-wide association from summary statistics

Train 5hmC peak imputation models from ROSMAP cis-hmC-QTL **summary statistics** with the
[OTTERS](https://github.com/daiqile96/OTTERS) framework (P+T, lassosum, SDPR, PRS-CS),
validate them against the individual-level `01ENModel/02b_EN_ROSMAP` elastic-net models,
then apply the weights to large white/EUR AD GWAS summary statistics for an ACAT-O
5hmC-wide association test. This extends the association test of `02ADSP` (which needs
individual-level genotypes) to any study releasing GWAS summary statistics, gaining power
from much larger sample sizes.


## Conceptual mapping (OTTERS gene → 5hmC peak)

| OTTERS object | 5hmC analogue |
|---|---|
| gene `TargetID` | peak_id (`CXXPXXXXXX`) |
| cis-eQTL summary statistics | per-peak marginal regression of residualized 5hmC on each cis-SNP (±1 Mb) |
| `exp_anno` | peak coordinates (`CHROM GeneStart GeneEnd TargetID`) |
| LD reference | ROSMAP 871 in-sample **and** 1000G EUR (hg38) — both, compared |
| training methods | P+T (0.05, 0.001), lassosum, SDPR, PRS-CS |
| TWAS test GWAS | external white/EUR AD GWAS summary statistics |

## Pipeline stages

| Folder | Input | Output |
|---|---|---|
| `00_setup/` | — | installed OTTERS/PRS-CS/SDPR/lassosum toolchain |
| `01_qtl_sumstats/` | 02b residuals + ROSMAP bfile | OTTERS sst (`CHROM POS A1 A2 Zscore TargetID N`) per chr; `exp_anno.txt` |
| `02_ld_reference/` | ROSMAP bfile; 1000G EUR hg38 | `rosmap` + `1kg_eur` PLINK panels |
| `03_train_otters/` | sst + anno + panel | per-peak per-method SNP weights (per panel) |
| `04_benchmark/` | weights + 02b/02a EN results | imputation R², concordance, MAP→ROS generalization, selected peaks |
| `05_gwas_harmonize/` | raw AD GWAS | `<name>.zscore.txt` (`CHROM POS A1 A2 Zscore`, hg38) |
| `06_twas/` | weights + harmonized GWAS | per-method TWAS p + ACAT-O omnibus + FDR |
| `07_results/` | omnibus tables | significant peaks, Manhattan/QQ, λ_GC diagnostics |

## Running new GWAS

`sh submit_gwas.sh` (on the HPC cluster, from `04SummStats/`) submits 05 harmonize → 06 TWAS →
07 results with `afterok` dependencies. To add a GWAS: add a row (with raw path) to
`05_gwas_harmonize/config_gwas.tsv`, add its name to `GWAS_LIST` in `slurm_05.sh` and
`slurm_06.sh` (finished GWAS×panel tasks are skipped automatically).

GWAS analysed: Bellenguez2022 (done 2026-06); Wightman2021_noUKB, Wightman2021 (PMID 34493870)
and ADRD2026_all/_noProxy, AD2026_noBiobank (PMID 42237039) submitted 2026-09-29.

## Conventions

- Scripts are written locally, then synced to the HPC cluster:
  `<PROJECT_DIR>/04SummStats`.
  Deploy: `rsync -avz --exclude results/ --exclude logs/ --exclude tools/ 04SummStats/ <USER>@<HPC_HOST>:<PROJECT_DIR>/04SummStats/`
- Run shell scripts with `sh script.sh` (do **not** `chmod +x`).
- SLURM array jobs use `#SBATCH --partition=spill`.
- Environments on the HPC cluster: R `module load r/4.5.0`; Python `module load anaconda && conda activate iqtl`; PLINK `module load plink/1.90b6.21`; bcftools `module load bcftools/1.23.1`.
- Two LD panels (`rosmap`, `1kg_eur`) are run in parallel throughout for comparison;
  the ROSMAP in-sample panel is the primary result.

## Key inputs (on the HPC cluster)

- 02b residuals/peaks: `<PROJECT_DIR>/01ENModel/02b_EN_ROSMAP/results/`
- ROSMAP QC bfile (hg38, 871; also the in-sample LD panel):
  `<ROSMAP_DATA_DIR>/GRCh38_CrossMap_sort_miss01_uniq_871_id_nodup_hwe10_maf05_remove_33_duplicated_variants`
