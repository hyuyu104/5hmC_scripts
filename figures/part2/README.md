# part2

Figure panels for manuscript **Section 2 / Figures 2–3** (+ Supplementary S4–S5). Panels write
to `figures/output/` as SVG.

| Script | Panel(s) | Data source |
|---|---|---|
| `01_fig2_5was_manhattan_qq.py` | Fig 2A/B/C — 5WAS Manhattan, QQ, top peaks (ROSMAP panel) | `07_results/.../all_twas_results.tsv`, `lambda_gc_summary.tsv`, `significant_fdr05.tsv` |
| `02_fig3_adsp_meta.py` | Fig 3A — AD case/control meta; Fig 3B — CSF pTau meta; Fig 3C — pTau per-study forest; writes `TableS_ptau_fdr_peaks.tsv` | `02ADSP/05_meta_analysis/.../assoc_meta.tsv`, `02ADSP/03_assoc_one_step/.../assoc_pTau_RAW.tsv` (+ `_per_study`) |
| `03_figS4_1kg_sensitivity.py` | Fig S4A/B — 1000G-panel 5WAS (sensitivity) | `all_twas_results.tsv` (panel=1kg_eur) |
| `04_figS5_adsp_secondary.py` | Fig S5 → **S6** in the 261105 draft — ADSP tau/pTau/cognition QQ | `02ADSP/03_assoc_one_step/.../assoc_all.tsv` |
| `05_figS5_cross_gwas.py` | **Fig S5** — (a) signed −log10 p heatmap of the union FDR peaks × 6 AD GWAS (sign = lead-model Z), (b) hits/λ per GWAS | `all_twas_results.tsv`, `direction_long_rosmap.tsv`, `cross_gwas_summary.tsv` |

**Shared style:** Fig S4/S5 import the color code + `manhattan_plot()` from `figures/style.py`
(distilled from `figures/test.ipynb`): `PRIMARY=darkblue` emphasis, `NEUTRAL=0.7` grey QQ points,
`THRESHOLD=red` dashed threshold, `tab20[-2:]` chromosome colors in Manhattans.

pTau is pre-specified as the primary biomarker endpoint; all endpoints (Tau, cognition) are
reported in Fig S5.

**261105 draft:** the primary 5WAS GWAS in 01/02/03 is **ADRD2026_all** (GCST90704646).
Manuscript numbering: the `2*` panels are Fig 3, the `3*` panels are Fig 4. Fig 3/S4 cap −log10 p
at 18, because ACAT-O can return p = 0.
Direction uses the OTTERS PRS-CS Z (`style.load_otters_z`, read from `06_twas/results/<gwas>/rosmap/chr*/PRScs.txt`).
Curated locus labels for the hits live in `style.AD_LOCUS_LABELS`. All scripts accept `HMC_BASE` / `HMC_PLOT_OUT` env overrides so they can run locally.
