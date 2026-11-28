# 05_peak_annotation

Where are the 2,059 genetically predictable 5hmC peaks (CV R² ≥ 0.10) located, compared with the
other tested autosomal peaks? This analysis supports the new Discussion paragraph on peak location
and the extended Figure S1. It also contributes to the cross-tissue paragraph, by comparing brain
chromatin states with blood, adipose and liver.

All coordinates are **hg38**. The 5hmC peak coordinates (`data/ROSMAP/hmc_gene_annotation.txt`,
BED 0-based starts) were checked against hg38 (the TOMM40 peak is at chr19:44.89 Mb).

## Scripts

| Script | Description |
|---|---|
| `00_download_refs.sh` | Run once on a **login node** (needs internet). Downloads Roadmap 15-state ChromHMM (hg38 liftover) for E073 brain DLPFC, E062 blood PBMC, E063 adipose and E066 liver; UCSC hg38 CpG islands; GENCODE v44 basic GTF → `ref/` |
| `01_peak_features.R` | Per-peak properties: predictable flag, CV R², local h², width, GC, CpG density and obs/exp, mean and SD of normalized 5hmC (871 samples), number of cis-SNPs in the training bim within [start − 1 Mb, end + 1 Mb] → `results/peak_features.tsv` |
| `02_annotate.R` | Gene feature at the peak midpoint (priority Promoter (TSS ± 2 kb) > 5′UTR > 3′UTR > Exon > Intron > Downstream (≤ 3 kb) > Distal intergenic); CpG context at the midpoint (Island > Shore (≤ 2 kb) > Shelf (2–4 kb) > Open sea); dominant ChromHMM state by bp in each of the 4 tissues, an "active" flag (TssA, TssAFlnk, TxFlnk, EnhG, Enh) and the cross-tissue activity pattern; flags for Zhao et al. AD/Aβ/PHF-tau differential 5hmC regions → `results/peak_annotation.tsv` |
| `03_enrichment.R` | Predictable vs non-predictable among tested peaks: property medians and Wilcoxon tests; a joint logistic model (OR per SD); per-category Fisher OR plus logistic ORs adjusted for (i) log width and (ii) log width, GC, CpG density, 5hmC mean/SD and log #cis-SNPs; BH FDR within each family; cross-tissue sharing among brain-active peaks → `results/{property_summary,property_joint_model,enrichment,cross_tissue}.tsv`, `results/summary.txt` |
| `04_plots.R` | Candidate Fig S1 panels → `results/plots/S1_{gene_feature,chromhmm,properties,cross_tissue}.{pdf,png}` |
| `slurm_all.sh` | Runs steps 01–04 in one job (`--partition=spill`, 48 GB) |

## Run

```sh
cd <PROJECT_DIR>/01ENModel/05_peak_annotation
sh 00_download_refs.sh          # login node, once
mkdir -p logs && sbatch slurm_all.sh
```

## Notes

- The ChromHMM state is the **dominant state by bp**, because peaks are wide (median 1.8 kb, max
  249 kb). Gene-feature and CpG context use the **peak midpoint**, as ChIPseeker/annotatr do.
  Wide peaks overlap more of every annotation, so the adjusted ORs are the ones to report.
- The values in `hmc_data_871.bed.gz` are already normalized (log scale). `hmc_mean` is the
  relative 5hmC level and `hmc_sd` is between-individual variability. These are covariates, not
  biology of interest: variability limits how predictable a peak can be.
- The Roadmap hg38 liftover leaves small gaps, so a few peaks have no ChromHMM state. They are
  reported as "Unannotated".

## Results (2026-11-23)

188,708 tested autosomal peaks, 2,059 of them predictable. "adj OR" is adjusted for log width, GC,
CpG density, 5hmC mean/SD and log #cis-SNPs; FDR is computed within each family.

- **Gene feature:** predictable peaks are enriched in distal intergenic regions (35.7% vs 30.1%;
  adj OR 1.24, FDR 3e-5) and downstream of genes (adj OR 1.44). They are depleted at promoters
  (adj OR 0.75), exons (0.33) and 3′UTRs (0.40). Introns show no clear difference (adj OR 0.92,
  FDR 0.08).
- **CpG context:** 95.5% of predictable peaks are in open sea, vs 92.4% of other peaks (adj OR
  4.1). They are depleted at CGI shores (0.25) and shelves (0.67). Almost no peak midpoints fall
  inside CpG islands (3 predictable peaks).
- **Brain chromatin (E073):** predictable peaks are enriched in quiescent chromatin (77.5% vs
  69.0%; adj OR 1.54). They are depleted in transcribed states (Tx 0.38, TxWk 0.75) and enhancers
  (7_Enh 0.34). Only 6 predictable peaks have an active state as their dominant state (adj OR
  0.18).
- **Peak properties:** predictable peaks have higher CpG density (OR 1.69 per SD), lower mean 5hmC
  (0.67), lower GC (0.63), more cis-SNPs (1.29) and are slightly wider (1.14).
- **Zhao AD differential 5hmC regions:** predictable peaks are depleted among them (AD adj OR 0.59,
  FDR 0.04; Aβ 0.22; PHF-tau 0.43).
- **Cross-tissue:** only 6 predictable peaks are brain-active, so this comparison is
  underpowered. Across all peaks, predictable peaks are less often active in blood, adipose or
  liver (adj OR 0.30–0.53). 97.5% of predictable peaks are inactive in all 4 tissues, vs 94.3% of
  other peaks.

**Interpretation:** genetically predictable 5hmC is concentrated in CpG-poor, distal, low-activity
regions and depleted at promoters, transcribed bodies and enhancers. This matches what bisulfite
mQTL studies report for CpGs under genetic control (open sea, away from CGIs), and fits lower
tolerance of cis-genetic variation at functional elements. The annotation therefore does not
support brain-specific enhancer activity as the explanation for the UKB transfer.
