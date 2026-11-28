# 05Supplementary/03_ad_gwas_overlap — overlap between the 2026 AD GWAS (and Wightman 2021)

Question: how much do the two 2026 European AD GWAS overlap (samples, variants, loci), and which
release can serve as an independent replication of the other?

| Label | Study | Build | Server path |
|---|---|---|---|
| `U_main` / `U_cc` / `U_newc` / `U_xukbb` | Uffelmann, Wightman et al. 2026 *Nature* (PGC-ALZ3; PMID 42951976), EUR: combined case-control+proxy / case-control only / new cohorts only / excluding UKB. 23andMe is removed from all of them | GRCh37 | `<GWAS_DIR>/AD42951976` |
| `B_main` / `B_noproxy` / `B_nobiobank` | EADB/IGAP/PGC-ALZ consensus ADRD 2026 *Nat Genet* (GCST90704646/7/8) | GRCh38 | `<GWAS_DIR>/AD42237039` |
| `W21_xukbb` / `W21_full` | Wightman 2021 *Nat Genet* (GCST013196 excl. UKB+23andMe; GCST013197 excl. 23andMe, z only) | GRCh37 | `<GWAS_DIR>/AD34493870` |

The two papers share most of their cohorts: IGAP sub-studies (incl. ROSMAP), UKB, FinnGen, deCODE, HUNT, DemGene,
Gothenburg, STSA, TwinGene, GR@ACE and Amsterdam. Together these are about 69% of the Nature EUR effective N and about 80% of the Nat Genet effective N.
EADB-core and Bonn are only in Nat Genet. The `newc` set (All of Us, CHB/DBDS, Regeneron, Estonian, Genentech, Lilly/J&J,
HUSK, Lifelines) has no cohort in Nat Genet Supplementary Table 1.

## Scripts (`sbatch slurm_run.sh`, spill, runs all steps)

| Script | What |
|---|---|
| `01_prep.R` | Writes each GWAS to `prep/<label>.tsv.gz` (SNP, CHR, BP, A1, A2, Z = beta/se, P, N = effective N). Rows without an rsID and duplicated rsIDs are dropped. W21 gets rsIDs from `U_main` (GRCh37 chr:pos + alleles). |
| `02_ldsc.sh` | `module load ldsc/1.0.1`. Munges to HapMap3 (`weifangl/ldsc/w_hm3.snplist`), then runs LDSC `--rg` for every pair with the 1000G EUR LD scores (`weifangl/ldsc/eur_w_ld_chr`). |
| `03_rg_summary.R` | Collects the rg logs into `results/ldsc_rg_pairs.tsv` (rg, gcov_int) and `results/ldsc_h2.tsv`. |
| `04_snp_compare.R` | For selected pairs, matched by rsID with alleles harmonised: variant overlap, z correlation (all SNPs and null SNPs), how many of a's GWS SNPs replicate in b, and GWS locus overlap (greedy ±500 kb clumping on shared SNPs). Writes `results/snp_locus_overlap.tsv` and `results/loci_U_main_vs_B_main.tsv`. |

How to read the results:
- `gcov_int` is the LDSC cross-trait intercept, ≈ ρ_pheno · N_shared / √(N1·N2). This is the sample-overlap signal. ≈ 0 means the two GWAS are independent.
- rg ≈ 1 is expected for the same trait.
- `r_z_null` only roughly cross-checks gcov_int: truncating to P > 0.05 attenuates it.
- Locus counts come from simple distance clumping on shared SNPs. They are not the papers' conditional-analysis loci.

## Results (2026-10-29)

**1. Sample overlap (LDSC gcov_int, ± SE; `results/ldsc_rg_pairs.tsv`).** h2 intercepts are 1.13–1.19
(1.04 for `U_newc`), so a gcov_int of ~1.1 means "the same samples".

| Pair | gcov_int | rg |
|---|---|---|
| U_main vs U_cc (nested subset, reference) | 1.09 ± 0.10 | 0.99 |
| **U_main vs B_main** | **0.67 ± 0.11** | 1.05 ± 0.02 |
| U_main vs B_noproxy | 0.61 ± 0.10 | 1.01 |
| U_main vs B_nobiobank | 0.40 ± 0.08 | 0.96 |
| U_xukbb vs B_main | 0.56 ± 0.10 | 1.08 |
| W21 (excl UKB) vs B_main | 0.63 ± 0.06 | — (rg > 1, W21 h2 imprecise) |
| **U_newc vs B_main / B_noproxy / B_nobiobank** | **0.07 / 0.07 / 0.08 (± 0.05–0.06)** | 0.97 / 0.91 / 0.81 |
| U_newc vs U_main (newc is nested in main) | 0.63 ± 0.05 | 0.95 |

Scaled by the h2 intercepts, the null z-scores of U_main and B_main correlate at about 0.57. That is heavy sample overlap,
in line with the ~70–80% of effective N that sits in shared cohorts. `U_newc` is the only release statistically
independent of the consensus GWAS (gcov_int not different from 0), with rg ≈ 1 to B.

**2. Variants (`results/snp_locus_overlap.tsv`).** Matched by rsID with alleles harmonised:
98.9% of U_main's 7.6M SNPs are in B_main. B_main has 20M variants, including rarer ones and indels, so those 7.5M are 37.5% of B_main.
z correlation over all shared SNPs: 0.65 for U_main vs B_main, 0.18 for U_newc vs B_main.

**3. GWS signals.** Every U_main GWS SNP (12,691) has the same sign in B_main. 99.6% have P < 0.05 there and
74% are GWS there. Loci from simple ±500 kb clumping on shared SNPs: of 119 U_main loci, 86 are GWS in B_main; of 100 B_main loci,
82 are GWS in U_main (list in `results/loci_U_main_vs_B_main.tsv`). Independent check: of 19 U_newc loci,
18 are GWS in B_main, and 92% of U_newc GWS SNPs are GWS in B_main.

**Implication.** Do not use U_main and B_main as discovery and replication, and do not meta-analyse them naively.
For an independent replication of a consensus/Bellenguez-based 5WAS, use `U_newc` (EUR Neff ≈ 110k). Any combined
analysis needs an overlap correction, e.g. with gcov_int / h2_int as the null-z correlation.
