# 06_twas — OTTERS Stage-II TWAS + ACAT-O

| Script | Description |
|---|---|
| `01_test.sh <gwas> <panel>` | `testing.py` for the 5 models over chr1–22 (only trained peaks via `exp_anno_selected.txt`). Output `/work` → `results/<gwas>/<panel>/chr<N>/<model>.txt` (cols incl. `TargetID FUSION_Z FUSION_PVAL`). |
| `02_acat_combine.R <gwas> <panel>` | ACAT-O (Cauchy) over the 5 models per peak → `omnibus_acat.tsv` (`p_omni`, `fdr`, `bonferroni`); restricted to `04_benchmark/selected_peaks_<panel>` when present. |
| `slurm_06.sh` | Array over GWAS × panel (6 × 2 = 12 tasks: Bellenguez2022, Wightman2021_noUKB, Wightman2021, ADRD2026_all, ADRD2026_noProxy, AD2026_noBiobank × rosmap/1kg_eur). Skips tasks whose GWAS isn't harmonized or whose `omnibus_acat.tsv` already exists. ~3–5 h per task. |

ACAT-O is a dependency-free Cauchy combination (equivalent to OTTERS' `acat.R`).
