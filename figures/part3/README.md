# part3

Figure panels for manuscript **Section 3 / Figure 4** (+ Supplementary S6–S7). Panels write to
`figures/output/` as SVG. All UKB panels read the **`03UKB/05_ukb400k`** re-analysis
(445,757 Europeans, REGENIE).

| Script | Panel(s) | Data source |
|---|---|---|
| `01_prep_bmi_relevance.py` | **data prep** → `bmi_peaks_annotated.tsv` (FDR/Bonf, distance to nearest BMI SNP, host-gene flag) | `03UKB/05_ukb400k/results/assoc/assoc_bmi.tsv` (env `HMC_UKB_RES`), `hmc_gene_annotation.txt`, `02_bmi_assoc/results/gwas_bmi_assoc.tsv`; writes into `05_ukb400k/results` |
| `02_fig4_bmi_manhattan_ecdf_perm.py` | Fig 4A/B/C — BMI Manhattan, distance ECDF, permutation | `bmi_peaks_annotated.tsv` |
| `03_figS6_forest_coverage.py` | Fig S6A/B — top-peak forest + liftover coverage QC | `bmi_peaks_annotated.tsv`, `00_liftover/.../peak_coverage.tsv` |
| `04_figS7_global.py` | Fig S7 → **S9** in the 261105 draft — global 5hmC AD case/control | `05Supplementary/01_global_5hmC/.../comparison_results.tsv` |
| `05_figS8_multi_trait.py` | **Fig S8** — UKB 9-trait panel: (a) QQ incl. permuted null, (b) own-trait GWAS-locus enrichment vs permutation null, (c) cross-trait fold-enrichment matrix | `03UKB/05_ukb400k/results/{assoc_all_traits,summary_traits}.tsv`, `enrichment/{enrichment_summary,cross_trait_matrix}.tsv` (env `HMC_UKB_MT`). S8b uses the Bonferroni set when it has a fold, else FDR |

**Shared style:** Fig 4 + S6/S7 import the color code + `manhattan_plot()` from `figures/style.py`
(distilled from `figures/test.ipynb`): `PRIMARY=darkblue` emphasis (sig peaks, forests, histograms),
`NEUTRAL=0.7` grey, `THRESHOLD=red` dashed, `ACCENT` (pastel) for the 2nd forest series, and
`tab20[-2:]` chromosome colors in the Manhattan. Fig 4A overlays the Bonferroni peaks in darkblue.

**Run `01_prep_bmi_relevance.py` first** — 02 and 03 depend on `bmi_peaks_annotated.tsv`.
The GWAS-Catalog parsing in `01` is deliberately simple (first CHR_ID/CHR_POS token); tighten it
if the catalog dump has multi-locus rows you care about.

**261105 draft numbering:** `4*` panels = Fig 5; `S6*` = Fig S7; `S8*` = Fig S8; `S7_global` = Fig S9.
