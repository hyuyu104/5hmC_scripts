# 06_exclude_rosmap — ADSP analyses without ROSMAP training participants

Re-runs the ADSP analyses after removing ROSMAP participants, who are the elastic-net training cohort.

1. **ADSP one-step analyses.** `03_assoc_one_step` per-cohort results
   contain ROS and MAP (AD case/control: "Religious Orders Study (ROS)", "Memory and Aging Project
   (MAP)"; cognition: "ROS", "MAP - Rush"). pTau/Tau (ADNI, Knight ADRC, NACC, WRAP) have no ROS/MAP.
2. **The binary-AD meta** (`05_meta_analysis`) pools ROSMAP *measured* 5hmC
   (AD ~ observed peak, ROS + MAP) with ADSP *predicted* 5hmC.

## Steps

| Script | What it does |
|---|---|
| `01_identity_check.R` | Max Pearson r of each ADSP sample's 2,059-peak predicted-5hmC vector against all 871 ROSMAP in-sample prediction vectors. Same person → r ≈ 1, unrelated → r ≈ 0. Finds ROSMAP participants filed under other ADSP cohort labels. Threshold `R_DUP = 0.8`. |
| `02_assoc_exclude.R` | Re-runs the six endpoints exactly as `03_assoc_one_step/05_assoc.R` after removing ROS/MAP-labelled samples and genetic matches. |
| `03_compare.R` | Original vs excluded per endpoint (N, cohorts, λ, FDR hits); binary AD at the 35 ADRD2026 5WAS hits under five versions (ROSMAP measured + ADSP, ADSP-only, ROSMAP measured only, ROSMAP predicted only, ROSMAP predicted + ADSP); pTau hits before/after; ADSP-only AD volcano. |

Run: `sh submit_all.sh` (one SLURM job, `spill`, R 4.5.0). Needs `docs/manuscript/261105/table_parts/table1.tsv`
(5WAS hit list + PRS-CS direction, from `docs/manuscript/261105/build_tables.py`).

## Outputs (`results/`)

- `endpoint_comparison.tsv`, `ad_versions_summary.tsv` (from `03_compare.R`)
- `assoc_AD.tsv` (ADSP only, ROSMAP excluded), `assoc_pTau_RAW*.tsv`, `assoc_all.tsv` (from `02_assoc_exclude.R`)
