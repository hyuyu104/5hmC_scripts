# 05Supplementary/02_ad_direction — why AD directions differ: summary-stat 5WAS vs individual-level ADSP

Question: the 13 FDR<0.05 5WAS peaks (OTTERS weights × Bellenguez2022, ROSMAP LD) agree in
direction with the individual-level AD analysis (02b EN predicted in ADSP) for only ~half of the
peaks. Is the cause the **model** (OTTERS vs EN), the **SNPs** (overlap/missingness), or the
**cohort** (ADSP vs GWAS)?

## Scripts

| Script | Job | What |
|---|---|---|
| `01_diag_chr.R` | `sbatch slurm_01.sh` (array 1-22, spill) | Per peak × model (EN, EN_adsp = EN restricted to SNPs found in ADSP WGS, P0.001, P0.05, lassosum, SDPR, PRScs): SNP counts (weights, in ROSMAP panel, allele-matched in GWAS, shared with EN, in ADSP); FUSION TWAS Z recomputed with ROSMAP LD (validated against OTTERS `FUSION_Z`, r > 0.9999); corr of each model's GReX with EN GReX in ROSMAP 871. |
| `02_summarize.R` | after 01 (needs `03` output for the power section) | Merges with 5WAS omnibus, ADSP-only AD (`02ADSP/03_assoc_one_step/results/assoc_AD.tsv`) and the ROSMAP-observed + ADSP-predicted meta (`02ADSP/05_meta_analysis`). |
| `03_apoe_check.R` | single job | ε4 (from `APOE_WGS`) vs AD in the exact ADSP AD sample of 05_assoc.R; APOE-peak predictor vs ε4. |

## Results (`results/`)

**1. The models agree.** On the same GWAS, EN and OTTERS PRS-CS Z's agree in sign for 13/13 FDR peaks,
98% of 5WAS p<0.05 peaks, 90% of all peaks (Spearman 0.93). GReX r(EN, PRS-CS) median 0.98.

**2. SNP overlap is not the cause.** Median [IQR] SNPs per peak (`snp_overlap_summary.tsv`, per-peak for
FDR peaks in `sig_peaks_snps.tsv`):

| Model | Weights | In GWAS | Shared w/ EN | GReX r vs EN |
|---|---|---|---|---|
| EN (02b) | 31 [21–46] | 20 [12–29] | — | 1 |
| EN in ADSP | 24 [16–36] (78% of EN) | 17 [10–25] | — | 0.997 |
| P+T 0.001 | 176 [111–287] | 108 [66–165] | 11 | 0.91 |
| P+T 0.05 | 444 [328–594] | 274 [208–360] | 15 | 0.89 |
| lassosum | 82 [20–2064] | 41 [12–1236] | 13 | 0.95 |
| SDPR | 2355 [1864–2968] | 1500 [1176–1906] | 15 | 0.98 |
| PRS-CS | 2384 [1913–2996] | 1511 [1187–1909] | 16 | 0.98 |

About 1/3 of every model's SNPs are missing from the harmonized GWAS (strand-ambiguous SNPs dropped, plus
imperfect coverage). About 22% of EN SNPs are missing in ADSP, but EN-on-ADSP-SNPs keeps the sign of the full
EN GWAS Z for 13/13 FDR peaks (Spearman 0.99 genome-wide).

**3. The discrepancy is cohort/power.** Same EN model, GWAS vs ADSP: sign agreement 6/13 FDR peaks,
55% of p<0.05 peaks, 50% overall. ADSP AD Neff ≈ 7.5k vs Bellenguez ≈ 283k, so the expected
Z_ADSP ≈ 0.16 × Z_GWAS. Most FDR peaks have |Z_GWAS| ≈ 3–5, so the expected |Z_ADSP| is ≈ 0.5–0.8 and a sign is
nearly a coin flip. The largest-effect peak (PICALM, expected −1.9) replicates (−2.34). The observed slope
(0.04 ± 0.025 on p<0.05 peaks) is below 0.16, but a regression of Z_ADSP on the noisy, winner's-curse-selected
Z_GWAS is expected to be attenuated.

**4. APOE peak (C19P083154)** is the one sign flip that is larger than noise (GWAS −9.8, ADSP +0.87, expected about −1.6).
ε4 itself replicates strongly in the ADSP sample (z = +13.4). The Bellenguez file has no rs429358/rs7412,
the EN SNPs (TOMM40/APOC1, 44.94–44.99 Mb) tag ε4 only weakly (r = −0.08 ROSMAP, −0.04 ADSP), and the 5WAS
signal is LD leakage from ε4 amplified by the ε4 effect size in a 283k GWAS. That tagging does not translate at N ≈ 10k.
Treat APOE as LD-confounded rather than a replicable 5hmC effect.

Also note: `02ADSP/05_meta_analysis` mixes **observed** 5hmC (ROS/MAP) with **predicted** 5hmC (ADSP). The ADSP-only
predicted results give the same picture. 05_assoc.R drops age "90+" subjects (age → NA), so many older
controls are lost.

---

## Part 2 (2026-10-28): ADSP's own AD summary statistics — OTTERS vs EN within one cohort

| Script | Job | What |
|---|---|---|
| `04_adsp_sumstats_chr.R` | `sbatch slurm_04.sh` (array 1-22, spill, 8 CPU) | ADSP AD GWAS over the union of all EN + OTTERS weight SNPs (per chr 50k–500k positions): same white AD sample as 05_assoc.R (10,161), **per-cohort logistic** AD ~ SNP + age + sex (plink2 `--glm firth-fallback`), cohorts with ≥5 cases and ≥5 controls (16; drops WRAP and University of Miami), cohort MAC ≥ 10, IVW on log-OR → `results/adsp_ss/adsp_AD_sumstats_chr*.tsv.gz`. Then FUSION TWAS Z for EN + 5 OTTERS models with ROSMAP LD and ADSP in-sample LD → `results/adsp_ss/twas_adsp_chr*.tsv`. |
| `05_indiv_logistic.R` | `slurm_05.sh` (runs 05 then 06) | Individual-level EN predicted 5hmC vs AD, re-analysed on the same footing (logistic, same 16 cohorts) → `indiv_EN_AD_logistic.tsv`; IVW weight shares → `indiv_weight_shares.tsv`. |
| `06_compare_adsp.R` | (in `slurm_05.sh`) | Concordance tables (`adsp_ss_concordance.tsv`), 13-peak table (`adsp_ss_sig_peaks.tsv`), ACAT-O on ADSP summary stats (`adsp_ss_acat.tsv`). |

Implementation notes:
- **ADSP VCF access:** the shipped `.tbi` files are older than the VCFs (BGZF read errors). Even with a fresh index, per-site `-R` lookups crawl on 36k-sample WGS records. 04 instead streams each VCF once (`bgzip -@7 -dc | grep -F` on `chrN\tPOS\t` prefixes | `bcftools view -S`): about 10 min for chr21, under 1 h for chr1. Extracted `geno.{bed,bim,fam}` are cached in `<SCRATCH_DIR>/scratch_02_ad_direction/chrNN/` for reruns.
- **Why logistic, not the 05_assoc.R LPM:** with a linear probability model the SE scales with √p(1−p). IVW therefore gives near-all-control cohorts huge weight: in 05_assoc.R's AD meta, **WRAP (2 cases / 561) takes a median 68% of the weight** and ADC (5,599, 70% cases) 16%. Under logistic IVW ADC takes 60%. Logistic-EN vs 05_assoc Z correlate only r = 0.49 across the 2,059 peaks.
- At SNP level the LPM also blows up: a cohort with 1 control gives a perfect fit for SNPs carried only by that subject (|Z| ~ 1e6). Hence the ≥5 cases/controls and MAC ≥ 10 filters.

### Results

**Sanity:** EN scored on the ADSP summary stats reproduces the individual-level (logistic) EN Z with r = 0.991
and the same sign for 97% of 2,059 peaks. The ROSMAP and ADSP LD references give the same answer.

**OTTERS vs EN, same ADSP summary stats (sign agreement, Spearman in brackets):**

| Peak set | P+T 0.001 | P+T 0.05 | lassosum | SDPR | PRS-CS |
|---|---|---|---|---|---|
| all 2,059 | 0.83 (0.84) | 0.81 (0.81) | 0.82 (0.74) | 0.85 (0.80) | 0.91 (0.95) |
| individual EN p<0.05 (134) | 1.00 | 0.99 | 0.93 | 0.94 | 1.00 |
| Bellenguez 5WAS FDR<0.05 (13) | 0.85 | 0.69 | 0.85 | 0.92 | 1.00 |

So within one cohort, OTTERS and EN agree on direction wherever there is signal; PRS-CS agrees with EN on
13/13 top peaks and 134/134 nominal peaks.

**Bellenguez 5WAS vs ADSP (13 FDR peaks, EN):** 10/13 same sign with the logistic ADSP analysis (vs 6/13 with
05_assoc.R). This matches the ≈78% expected from the power gap (Part 1). The 3 discordant peaks (SPPL2A,
chr6:19.0M, SLC24A4) all have |Z_ADSP| < 0.6. APOE (C19P083154) is ≈0 in ADSP (−0.08), consistent with ε4 LD leakage.

**ADSP-only summary-stat 5WAS (ACAT-O):** 0 FDR<0.05 (min p 2.2e-4). The individual logistic EN gives 134 p<0.05 and 0 FDR.

**Implication for 02ADSP:** the binary-AD results in `02ADSP/03_assoc_one_step` (and `05_meta_analysis`, Fig 3A)
use the LPM + IVW and are dominated by WRAP. Re-running them with per-cohort logistic regression (or excluding
cohorts with <5 cases/controls) is recommended. Quantitative outcomes (Tau, pTau, cognition) are unaffected.
