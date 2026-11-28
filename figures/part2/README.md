# part2 — "A 5hmC-wide association study identifies AD loci with individual-level replication"

Figure panels for manuscript **Section 2 / Figures 2–3** (+ Supplementary S4–S5). Panels write
to `figures/output/` as SVG.

| Script | Panel(s) | Data source |
|---|---|---|
| `01_fig2_5was_manhattan_qq.py` | Fig 2A/B/C — 5WAS Manhattan, QQ, top peaks (ROSMAP panel) | `07_results/.../all_twas_results.tsv`, `lambda_gc_summary.tsv`, `significant_fdr05.tsv` |
| `02_fig3_adsp_meta.py` | Fig 3A — AD case/control meta (0 FDR); Fig 3B — CSF pTau meta (**3 FDR peaks**); Fig 3C — pTau per-study forest; writes `TableS_ptau_fdr_peaks.tsv` | `02ADSP/05_meta_analysis/.../assoc_meta.tsv`, `02ADSP/03_assoc_one_step/.../assoc_pTau_RAW.tsv` (+ `_per_study`) |
| `03_figS4_1kg_sensitivity.py` | Fig S4A/B — 1000G-panel 5WAS (inflated, sensitivity) | `all_twas_results.tsv` (panel=1kg_eur) |
| `04_figS5_adsp_secondary.py` | Fig S5 → **S6** in the 261105 draft — ADSP tau/pTau/cognition QQ | `02ADSP/03_assoc_one_step/.../assoc_all.tsv` |
| `05_figS5_cross_gwas.py` | **Fig S5 (new, Nov 2026)** — (a) signed −log10 p heatmap of the 54 union FDR peaks × 6 AD GWAS (sign = lead-model Z), (b) hits/λ per GWAS | `all_twas_results.tsv`, `direction_long_rosmap.tsv`, `cross_gwas_summary.tsv` |

**Shared style:** Fig S4/S5 import the color code + `manhattan_plot()` from `figures/style.py`
(distilled from `figures/test.ipynb`): `PRIMARY=darkblue` emphasis, `NEUTRAL=0.7` grey QQ points,
`THRESHOLD=red` dashed threshold, `tab20[-2:]` chromosome colors in Manhattans.

**Reality check / framing:** binary AD case/control meta has **0 FDR / 0 Bonferroni** peaks. The
quantitative **CSF pTau** biomarker yields **3 FDR<0.05 peaks** — *PDPR* (chr16:70.1M), *ERBIN*
(chr5:66.0M), and a chr6:81.1M intergenic peak (each ~2–3/4 studies directionally consistent;
*FYN*, a tau kinase, just below threshold). These pTau peaks are **distinct from the 5WAS AD
loci** — present them as a *co-equal, complementary* biomarker endpoint, not as replication of the
5WAS discovery loci. pTau is pre-specified as the primary biomarker endpoint; all endpoints (Tau,
cognition) reported in Fig S5.

**Nov 2026 update (261105 draft):** the primary 5WAS GWAS is now **ADRD2026_all** (GCST90704646),
replacing Bellenguez2022 in 01/02/03. Manuscript numbering shifted: the `2*` panels are Fig 3, the `3*`
panels are Fig 4. Fig 3/S4 cap −log10 p at 18, because ACAT-O returns p = 0 at APOE, PICALM and MS4A6E.
Direction uses the OTTERS PRS-CS Z (`style.load_otters_z`, read from `06_twas/results/<gwas>/rosmap/chr*/PRScs.txt`),
which gives 29/35 same direction vs the ADSP meta. Curated locus labels for the 35 hits live in
`style.AD_LOCUS_LABELS`. All scripts accept `HMC_BASE` / `HMC_PLOT_OUT` env overrides so they can run locally.
