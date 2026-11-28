# 06_exclude_rosmap — ADSP analyses without ROSMAP training participants

Two problems found in the Nov 2026 manuscript check:

1. **ADSP one-step analyses include ROSMAP participants.** `03_assoc_one_step` per-cohort results
   contain ROS and MAP (AD case/control: "Religious Orders Study (ROS)", "Memory and Aging Project
   (MAP)"; cognition: "ROS", "MAP - Rush"). They are the elastic-net training cohort, yet the
   Methods say they were excluded. pTau/Tau (ADNI, Knight ADRC, NACC, WRAP) have no ROS/MAP.
2. **The binary-AD meta in Table 2 / Fig 4A** (`05_meta_analysis`) pools ROSMAP *measured* 5hmC
   (AD ~ observed peak, ROS + MAP) with ADSP *predicted* 5hmC. ROS + MAP carry most of the IVW weight.

## Steps

| Script | What it does |
|---|---|
| `01_identity_check.R` | Max Pearson r of each ADSP sample's 2,059-peak predicted-5hmC vector against all 871 ROSMAP in-sample prediction vectors. Same person → r ≈ 1, unrelated → r ≈ 0. Finds ROSMAP participants filed under other ADSP cohort labels. Threshold `R_DUP = 0.8`. |
| `02_assoc_exclude.R` | Re-runs the six endpoints exactly as `03_assoc_one_step/05_assoc.R` after removing ROS/MAP-labelled samples and genetic matches. |
| `03_compare.R` | Original vs excluded per endpoint (N, cohorts, λ, FDR hits); binary AD at the 35 ADRD2026 5WAS hits under five versions (manuscript meta, ADSP-only, ROSMAP measured only, ROSMAP predicted only, ROSMAP predicted + ADSP); pTau hits before/after; ADSP-only AD volcano. |

Run: `sh submit_all.sh` (one SLURM job, `spill`, R 4.5.0). Needs `docs/manuscript/261105/table_parts/table1.tsv`
(5WAS hit list + PRS-CS direction, from `docs/manuscript/261105/build_tables.py`).

## Results (2026-11-10)

**Identity check.**
- 506 ADSP samples are genetic duplicates of 506 distinct ROSMAP participants (r 0.75–0.94; unrelated people have median r 0.09). All 506 carry a ROS/MAP label. No ROSMAP participant is hidden under another cohort label.
- The 9 unlabelled samples with r 0.30–0.50 all match the same two ROSMAP samples (SM-CJFN2, SM-CTEFB). Those two are outlying prediction vectors, not relatives.
- 1,178 ROS/MAP-labelled samples were excluded. 728 of them have predictions, including people with no 5hmC data, so the exclusion is conservative.

**Endpoints** (`endpoint_comparison.tsv`).
- Tau and pTau are unchanged: they never included ROS/MAP. The 3 pTau FDR hits are identical.
- AD: 9,518 → 9,089 participants (16 → 14 cohorts); λ 1.08 → 1.11; 0 FDR hits.
- PHC_MEM, PHC_EXF and PHC_LAN lose ROS and MAP-Rush: λ 1.29 / 1.07 / 1.10; 0 FDR hits. The z values correlate 0.97–0.99 with the original run.

**Binary AD at the 35 5WAS hits** (`ad_versions_summary.tsv`):

| Version | Same direction | Sign test p | Nominal p < 0.05 |
|---|---|---|---|
| 1 Manuscript (ROSMAP measured + ADSP) | 29/35 | 6e-5 | 0 |
| 2 ADSP only, ROSMAP excluded | 24/35 | 0.02 | 3 (PICALM, TSPAN14, IQCK; all same direction) |
| 3 ROSMAP measured only | 19/35 | 0.37 | 1 |
| 4 ROSMAP predicted only (in-sample) | 16/35 | 0.75 | 1 |
| 5 ROSMAP predicted + ADSP | 26/35 | 0.003 | 2 |

ROSMAP measured 5hmC carries a median 62% of the IVW weight in version 1.

**Downstream (decided 2026-11-10):** these results are now the manuscript's ADSP results.
- Fig 4A, Table 2: `results/assoc_AD.tsv` (version 2, ADSP only).
- Fig 4B/C, Table S1: `results/assoc_pTau_RAW*.tsv`.
- Fig S6: `results/assoc_all.tsv`.

The scripts that read them are `figures/part2/02_fig3_adsp_meta.py`, `figures/part2/04_figS5_adsp_secondary.py` and `docs/manuscript/261105/build_tables.py`. `02ADSP/05_meta_analysis` (ROSMAP measured + ADSP) is no longer used.
