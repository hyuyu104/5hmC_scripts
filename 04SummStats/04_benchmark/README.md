# 04_benchmark — validate OTTERS vs the 02b elastic-net models

Run after training. Scoring is done directly in R from the weight files (`…TargetID ES`)
applied to ROSMAP dosages (allele-harmonized to A1), avoiding OTTERS `imputing.py`.

| Script | Description |
|---|---|
| `01_impute_r2.R <panel>` | In-sample (optimistic) imputation R² per peak/model vs observed 02b residuals → `impute_r2_<panel>.tsv`. |
| `02_concordance.R` | R²-level concordance vs 02b `mean_cv_R2` (Spearman, pass counts) + SNP-level weight Jaccard vs the EN models. |
| `03_map_to_ros.R <panel>` | Honest generalization: MAP-trained weights → held-out ROS R² vs `02a_EN_MAP` test_R2. Needs `SST_SET=MAP` training. |
| `04_select_peaks.R` | Carried-forward peaks for TWAS: in-sample R² ≥ 0.10 in ≥1 model → `selected_peaks_<panel>.tsv`. |

Benchmark is computed on the trained heritable set (per the scope decision).
