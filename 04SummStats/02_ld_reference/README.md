# 02_ld_reference — LD panels (both compared)

| Script | Output |
|---|---|
| `01_rosmap_panel.sh` | `results/rosmap.{bed,bim,fam}` (genome-wide symlink to the 871 QC bfile) + **`results/rosmap_chr/chr<N>`** per-chromosome bfiles (OTTERS extracts per gene; per-chr keeps it fast). |
| `02_build_1kg_eur_hg38.sh` | `results/1kg_eur/chr<N>` per-chr bfiles: 503 EUR samples from the NYGC high-coverage **GRCh38** release, biallelic SNPs, MAF≥0.01, numeric chroms + `CHR:POS` IDs (matching ROSMAP). SLURM array 1–22, output on `/work`. |

Both panels are hg38 (matching the QTL sst build). ROSMAP in-sample is the primary panel;
1000G EUR is the "summstats-only realistic" comparison.

Source 1000G: `<KG_DIR>/high-coverage/orig/...GRM_WGS_2020-08-05_chr<N>.recalibrated_variants.vcf.gz`; EUR list `<KG_DIR>/phase_3/ID/EUR.IDs`.
