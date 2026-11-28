# 07_results — significant peaks + diagnostics

| Script | Output |
|---|---|
| `01_significant_peaks.R` | `all_twas_results.tsv` (every GWAS×panel×peak with `p_omni`, `fdr`, `bonferroni`, coords) + `significant_fdr05.tsv`; flags overlap with the few `02ADSP` hits. |
| `03_cross_gwas.R` | Cross-GWAS comparison per panel: `cross_gwas_summary.tsv` (λ_GC, FDR/Bonferroni counts per GWAS×panel), `cross_gwas_peaks_<panel>.tsv` (wide p_omni for peaks FDR<0.05 in any GWAS + `n_gwas_fdr05`), `cross_gwas_logp_cor_<panel>.tsv` (Spearman of −log10 p between GWAS). |
| `04_direction.R [panel]` | Direction consistency for the union FDR peaks: signed Z of the min-p method per peak×GWAS (`direction_long_<panel>.tsv`), per-peak sign agreement across GWAS vs the strongest GWAS + method agreement (`direction_peaks_<panel>.tsv`), pairwise GWAS sign concordance (`direction_pairwise_<panel>.tsv`). + = higher predicted 5hmC → higher AD risk. |
| `02_plots.R` | Per GWAS×panel Manhattan + QQ PNGs and `lambda_gc_summary.tsv` (TWAS genomic inflation; integer-overflow-safe positions per commit 7d26e5c). |

Interpretation: ROSMAP in-sample panel is primary; compare vs 1kg_eur. Watch λ_GC ≫ 1
(LD/build mismatch). Significant peaks are the 5hmC-wide association discoveries.

## Results (2026-09-29; 6 GWAS; archived in `summary/` and `../plots_twas/`)

ROSMAP panel: 54 peaks FDR<0.05 in ≥1 GWAS, 27 in ≥2, 9 in all 6 (PICALM, MS4A, APOE,
ADAM10, chr7:12.2M ×2, chr14:92.4M, chr10:80.4M, chr10:58.2M). Direction: 48/54 peaks have the
same sign in all 6 GWAS; every peak is sign-consistent across the GWAS where it is FDR-significant;
the 6 inconsistent peaks are single-GWAS (mostly Wightman) hits with low cross-method sign
agreement (C14P056312, C10P018723 flip sign between GWAS at nominal p). 1kg_eur panel is
inflated (λ 1.6–1.9) for every GWAS — ROSMAP panel is primary.
