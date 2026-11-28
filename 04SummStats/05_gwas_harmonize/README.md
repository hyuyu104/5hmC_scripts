# 05_gwas_harmonize — AD GWAS → OTTERS testing format

Produces `results/<name>.zscore.txt` (`CHROM POS A1 A2 Zscore`, hg38, autosomes, biallelic
SNPs, strand-ambiguous and duplicated-position SNPs dropped). A1 = effect allele.

| Script | Description |
|---|---|
| `config_gwas.tsv` | One row per GWAS: family, build, source, **raw file path**, notes. |
| `01_liftover_util.R` | `rtracklayer` hg19→hg38 (the `liftOver` binary is broken on RHEL9). Drops unmapped, multi-mapping and cross-chromosome lifts. Needs `hg19ToHg38.over.chain` (staged on the HPC cluster; `slurm_05.sh` re-downloads it if missing). |
| `02_harmonize_gwas.R <name> [<raw> <build>]` | Map source columns → `CHROM POS A1 A2 Zscore`; raw path/build from config if not given. Bellenguez2022 uses GWAS Catalog `hm_*` columns; any GWAS-SSF file (`chromosome base_pair_location effect_allele other_allele ...`) is mapped generically (Zscore = `z_score` if present, else `beta/standard_error`). |
| `03_check_gwas.R <file>` | Assert format + report λ_GC (early inflation read). |
| `slurm_05.sh` | Array: harmonize + check each GWAS in `GWAS_LIST`. |

## Harmonized GWAS

| name | source | build | N | notes |
|---|---|---|---|---|
| Bellenguez2022 | GCST90027158 | hg38 | 788,989 | EADB clinical + proxy AD (harmonized earlier, before dup-position filter) |
| Wightman2021_noUKB | GCST013196 (PMID 34493870) | hg19→hg38 | 398,058 | IVW beta/SE; excludes 23andMe and UKB |
| Wightman2021 | GCST013197 (PMID 34493870) | hg19→hg38 | 762,917 | sample-size-weighted `z_score` only; excludes 23andMe, includes UKB proxy |
| ADRD2026_all | GCST90704646 (PMID 42237039) | hg38 | 978,514 | AD/ADRD consensus meta; includes proxy + biobanks |
| ADRD2026_noProxy | GCST90704647 (PMID 42237039) | hg38 | 1,119,443 | proxy cases excluded |
| AD2026_noBiobank | GCST90704648 (PMID 42237039) | hg38 | 147,103 | large biobanks excluded (clinically defined AD) |

Raw files: `<GWAS_DIR>/AD34493870/GCST01319{6,7}/`,
`<GWAS_DIR>/AD42237039/GCST9070464{6,7,8}/` (GWAS Catalog, not harmonised;
Wightman README states GRCh37, ADRD2026 meta-yaml states GRCh38).
