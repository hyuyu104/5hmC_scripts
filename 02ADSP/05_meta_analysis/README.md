# 05_meta_analysis — Cross-cohort IVW meta-analysis for AD (NIA-AA)

Combines ROSMAP-proper (ROS + MAP) and ADSP (16 external cohorts) per-study association results via inverse-variance weighted (IVW) fixed-effect meta-analysis to improve power for detecting 5hmC–AD associations.

## Inputs

| File | Description |
|------|-------------|
| `01ENModel/04_verify_assoc/results/assoc/observed_ad_nia_aa.tsv` | ROSMAP per-study AD associations (ROS, MAP); columns: `peak_id, beta, se, stat, pval, study` |
| `02ADSP/03_assoc_one_step/results/assoc_AD_per_study.tsv` | ADSP per-study AD associations (**logistic, log-OR**; cohorts with ≥5 cases and ≥5 controls, 16 incl. ROS/MAP); columns: `peak_id, study, beta, se, t_stat (z), p_value, n` |
| `data/ROSMAP/hmc_gene_annotation.txt` | Peak genomic coordinates and gene annotations |

**Scale (2026-10-28):** both inputs are now per-study logistic regressions (log-OR). Before, ADSP used a linear probability model, so IVW pooled log-ORs with LPM betas, and the ADSP side was dominated by WRAP (2 cases); see `02ADSP/03_assoc_one_step/README.md`. The predictor still differs by design: observed 5hmC in ROS/MAP vs predicted 5hmC in ADSP.

**Note:** MAP and ROS are present in both inputs. They are excluded from the ADSP file before combining to avoid double-counting samples.

## Scripts

| Script | Purpose |
|--------|---------|
| `01_meta_analysis.R` | Harmonise inputs, exclude MAP/ROS from ADSP, run IVW meta-analysis, apply FDR/Bonferroni |
| `02_plots.R` | Generate summary bar chart, volcano, Manhattan, and forest plots |
| `run_meta_analysis.sh` | SLURM job running both scripts sequentially |

## Outputs (`results/`)

| File | Description |
|------|-------------|
| `assoc_per_study.tsv` | Harmonised per-study table (ROSMAP + ADSP excluding MAP/ROS) |
| `assoc_meta.tsv` | IVW meta results: `peak_id, beta_meta, se_meta, z_meta, p_meta, fdr_p, bonf_p, n_studies, n_total, n_rosmap, n_adsp` |
| `significance_summary.tsv` | n_tested, n_fdr05, n_bonf05 for combined analysis |
| `significance_comparison.tsv` | Side-by-side ADSP-only vs combined significance counts |
| `plots/summary_counts.pdf` | Bar chart of significant peaks by threshold |
| `plots/volcano.pdf` | β_meta vs −log10(p) with threshold lines and gene labels |
| `plots/manhattan.pdf` | Genomic position vs −log10(p) |
| `plots/forest.pdf` | 95% CI forest plot for significant peaks (omitted if none) |

## Running

```bash
sbatch run_meta_analysis.sh
# or locally:
sh run_meta_analysis.sh
```

> **Superseded (2026-11-10):** this pooled ROSMAP *measured* 5hmC with ADSP *predicted* 5hmC (ROSMAP carried ~62% of the weight). The manuscript now uses the ADSP-only analysis in `../06_exclude_rosmap/`.
