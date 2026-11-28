# 03_train_otters — OTTERS Stage-I weight training

Trains 5hmC imputation weights for the **2,059 02b-heritable peaks** (`exp_anno_selected.txt`,
`mean_cv_R2 ≥ 0.10`) — training all 189k is infeasible (~10 min/peak from SDPR/PRS-CS MCMC).

| Script | Description |
|---|---|
| `00_smoke_train.sh` | Compute-node smoke (3 chr22 peaks). **Must run via SLURM** — login nodes kill the MCMC. |
| `01_train.sh <panel> <chr>` | Train all 4 methods for one panel+chr; `SST_SET=MAP` for the benchmark weights. Output → `/work` exposed as `results/<panel>/chr<N>/{P0.001,P0.05,lassosum,SDPR,PRScs}.txt` (cols `CHROM POS A1 A2 TargetID ES`). |
| `slurm_03.sh` | Array 1–44: tasks 1–22 = rosmap chr1–22, 23–44 = 1kg_eur chr1–22. `--partition=spill`, `--time=4-00:00:00`. |

Stage-I uses `--models=PT,lassosum,SDPR,PRScs` + `--lassosum_ld_blocks=EUR.hg38`; P+T
expands to P0.001/P0.05 at Stage II.

Run: `sbatch slurm_03.sh` (ALL); benchmark weights: `sbatch --export=ALL,SST_SET=MAP slurm_03.sh`.
