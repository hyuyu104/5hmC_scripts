# 05_peak_annotation

Where are the 2,059 genetically predictable 5hmC peaks (CV R² ≥ 0.10) located, compared with the
other tested autosomal peaks? It also compares brain chromatin states with blood, adipose and liver.

All coordinates are **hg38**. The 5hmC peak coordinates (`data/ROSMAP/hmc_gene_annotation.txt`,
BED 0-based starts) were checked against hg38 (the TOMM40 peak is at chr19:44.89 Mb).

## Scripts

| Script | Description |
|---|---|
| `00_download_refs.sh` | Run once on a **login node** (needs internet). Downloads Roadmap 15-state ChromHMM (hg38 liftover) for E073 brain DLPFC, E062 blood PBMC, E063 adipose and E066 liver; UCSC hg38 CpG islands; GENCODE v44 basic GTF → `ref/` |
| `01_peak_features.R` | Per-peak properties: predictable flag, CV R², local h², width, GC, CpG density and obs/exp, mean and SD of normalized 5hmC (871 samples), number of cis-SNPs in the training bim within [start − 1 Mb, end + 1 Mb] → `results/peak_features.tsv` |
| `02_annotate.R` | Gene feature at the peak midpoint (priority Promoter (TSS ± 2 kb) > 5′UTR > 3′UTR > Exon > Intron > Downstream (≤ 3 kb) > Distal intergenic); CpG context at the midpoint (Island > Shore (≤ 2 kb) > Shelf (2–4 kb) > Open sea); dominant ChromHMM state by bp in each of the 4 tissues, an "active" flag (TssA, TssAFlnk, TxFlnk, EnhG, Enh) and the cross-tissue activity pattern; flags for Zhao et al. AD/Aβ/PHF-tau differential 5hmC regions → `results/peak_annotation.tsv` |
| `03_enrichment.R` | Predictable vs non-predictable among tested peaks: property medians and Wilcoxon tests; a joint logistic model (OR per SD); per-category Fisher OR plus logistic ORs adjusted for (i) log width and (ii) log width, GC, CpG density, 5hmC mean/SD and log #cis-SNPs; BH FDR within each family; cross-tissue sharing among brain-active peaks → `results/{property_summary,property_joint_model,enrichment,cross_tissue}.tsv`, `results/summary.txt` |
| `04_plots.R` | Plots → `results/plots/S1_{gene_feature,chromhmm,properties,cross_tissue}.{pdf,png}` |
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
  Wide peaks overlap more of every annotation, so ORs are also computed adjusted for width.
- The values in `hmc_data_871.bed.gz` are already normalized (log scale). `hmc_mean` is the
  relative 5hmC level and `hmc_sd` is between-individual variability. These are covariates.
- The Roadmap hg38 liftover leaves small gaps, so a few peaks have no ChromHMM state. They are
  reported as "Unannotated".
