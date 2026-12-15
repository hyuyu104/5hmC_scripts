# 05Supplementary/03_ad_gwas_overlap — overlap between the 2026 AD GWAS (and Wightman 2021)

Question: how much do the two 2026 European AD GWAS overlap (samples, variants, loci), and which
release can serve as an independent replication of the other?

| Label | Study | Build | Server path |
|---|---|---|---|
| `U_main` / `U_cc` / `U_newc` / `U_xukbb` | Uffelmann, Wightman et al. 2026 *Nature* (PGC-ALZ3; PMID 42951976), EUR: combined case-control+proxy / case-control only / new cohorts only / excluding UKB. 23andMe is removed from all of them | GRCh37 | `<GWAS_DIR>/AD42951976` |
| `B_main` / `B_noproxy` / `B_nobiobank` | EADB/IGAP/PGC-ALZ consensus ADRD 2026 *Nat Genet* (GCST90704646/7/8) | GRCh38 | `<GWAS_DIR>/AD42237039` |
| `W21_xukbb` / `W21_full` | Wightman 2021 *Nat Genet* (GCST013196 excl. UKB+23andMe; GCST013197 excl. 23andMe, z only) | GRCh37 | `<GWAS_DIR>/AD34493870` |

## Scripts (`sbatch slurm_run.sh`, spill, runs all steps)

| Script | What |
|---|---|
| `01_prep.R` | Writes each GWAS to `prep/<label>.tsv.gz` (SNP, CHR, BP, A1, A2, Z = beta/se, P, N = effective N). Rows without an rsID and duplicated rsIDs are dropped. W21 gets rsIDs from `U_main` (GRCh37 chr:pos + alleles). |
| `02_ldsc.sh` | `module load ldsc/1.0.1`. Munges to HapMap3 (`weifangl/ldsc/w_hm3.snplist`), then runs LDSC `--rg` for every pair with the 1000G EUR LD scores (`weifangl/ldsc/eur_w_ld_chr`). |
| `03_rg_summary.R` | Collects the rg logs into `results/ldsc_rg_pairs.tsv` (rg, gcov_int) and `results/ldsc_h2.tsv`. |
| `04_snp_compare.R` | For selected pairs, matched by rsID with alleles harmonised: variant overlap, z correlation (all SNPs and null SNPs), how many of a's GWS SNPs replicate in b, and GWS locus overlap (greedy ±500 kb clumping on shared SNPs). Writes `results/snp_locus_overlap.tsv` and `results/loci_U_main_vs_B_main.tsv`. |

Notes on outputs:
- `gcov_int` is the LDSC cross-trait intercept, ≈ ρ_pheno · N_shared / √(N1·N2).
- `r_z_null` is the z correlation truncated to P > 0.05 SNPs.
- Locus counts come from simple distance clumping on shared SNPs. They are not the papers' conditional-analysis loci.
