# 07_results — significant peaks + diagnostics

| Script | Output |
|---|---|
| `01_significant_peaks.R` | `all_twas_results.tsv` (every GWAS×panel×peak with `p_omni`, `fdr`, `bonferroni`, coords) + `significant_fdr05.tsv`; flags overlap with `02ADSP` hits. |
| `03_cross_gwas.R` | Cross-GWAS comparison per panel: `cross_gwas_summary.tsv` (λ_GC, FDR/Bonferroni counts per GWAS×panel), `cross_gwas_peaks_<panel>.tsv` (wide p_omni for peaks FDR<0.05 in any GWAS + `n_gwas_fdr05`), `cross_gwas_logp_cor_<panel>.tsv` (Spearman of −log10 p between GWAS). |
| `04_direction.R [panel]` | Direction consistency for the union FDR peaks: signed Z of the min-p method per peak×GWAS (`direction_long_<panel>.tsv`), per-peak sign agreement across GWAS vs the strongest GWAS + method agreement (`direction_peaks_<panel>.tsv`), pairwise GWAS sign concordance (`direction_pairwise_<panel>.tsv`). + = higher predicted 5hmC → higher AD risk. |
| `02_plots.R` | Per GWAS×panel Manhattan + QQ PNGs and `lambda_gc_summary.tsv` (TWAS genomic inflation; integer-overflow-safe positions). |
