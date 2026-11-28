# part1 — "Genetic prediction of brain 5hmC recovers heritable, disease-relevant signal"

Figure panels for manuscript **Section 1 / Figure 1** (+ Supplementary S1–S3). Each script is a
`# %%`-cell Python file: real data loading first, then an editable plotting block delimited by
`####...` / `# --- Figure X ended ---`. Panels are written to `figures/output/` as SVG.

| Script | Panel(s) | Data source |
|---|---|---|
| `00_fig1a_manhattan.py` | Fig 1A (manuscript Fig 2A) — Manhattan of CV-R² (predictable peaks in PRIMARY) | `all_peaks_cv_r2.tsv` + `heritability_all_results.tsv` |
| `01_fig1b_cvr2_distribution.py` | Fig 1B — CV-R² distribution of predictable peaks | `02b_EN_ROSMAP/.../all_peaks_cv_r2.tsv` |
| `02_fig1c_heritability_vs_cvr2.py` | Fig 1C — local h² vs CV-R² | `+ 01_heritability/.../heritability_all_results.tsv` |
| `03_fig1d_concordance_summary.py` | Fig 1D — horizontal bar of predicted-vs-observed concordance (Spearman ρ) across 10 phenotypes at well-predicted peaks (CV-R² > 0.5) | `04_verify_assoc/.../meta_results.tsv` + `04_benchmark/.../concordance_best_per_peak.tsv` (mean_cv_R2) |
| `04_figS1_modelsize_annotation.py` | Fig S1 — (a) EN model size; (b) gene feature + CpG-island context; (c) brain DLPFC (E073) ChromHMM adjusted-OR forest; (d) peak properties with joint OR/SD | `all_peaks_cv_r2.tsv` + `01ENModel/05_peak_annotation/results/{enrichment,property_joint_model,peak_annotation}.tsv` |
| `05_figS2_per_phenotype_concordance.py` | Fig S2 — concordance vs model quality: (a) 4 density scatters of the top trait at CV-R² > 0.1/0.2/0.3/0.5; (b) grouped bar of ρ for all 10 phenotypes × 4 cutoffs (pastel) | `04_verify_assoc/.../meta_results.tsv` + `04_benchmark/.../concordance_best_per_peak.tsv` |
| `06_figS3_otters_benchmark.py` | Fig S3 — OTTERS vs EN benchmark | `04SummStats/04_benchmark/results/*` |

**Shared style:** color code + rcParams live in `figures/style.py` (distilled from `figures/test.ipynb`):
`PRIMARY=darkblue` for emphasis (selected/sig peaks, histograms, top hits), `NEUTRAL=0.7` grey for
QQ/background, `THRESHOLD=red` dashed for thresholds, `ACCENT`/`DENSITY_CMAP` for accents/2D density,
and `manhattan_plot()` (`tab20[-2:]` chromosome colors) for all Manhattans. Fig S1/S2/S3 import it.

**Manuscript Fig 1** is a manual schematic (no script); file prefixes `1*` = manuscript Fig 2.
**Nov 2026:** `00`–`02` are the user's 9/20–21 server versions, now synced locally (BASE → /vast, `HMC_BASE`/`HMC_PLOT_OUT` overrides, "mean CV R²" → "CV R²", tight bbox + PNG output).
**Nov 23 2026:** the Fig S1b host-gene placeholder was replaced by panels b–d, built from `01ENModel/05_peak_annotation`. Run that analysis first.
