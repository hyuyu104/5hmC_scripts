# %%
# Figure 4 — brain-derived models transfer to UK Biobank BMI
#   (A) Manhattan/volcano  (B) distance-to-BMI-SNP ECDF  (C) permutation enrichment
#   Requires 01_prep_bmi_relevance.py output: bmi_peaks_annotated.tsv
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
OUTDIR = os.environ.get("HMC_PLOT_OUT", os.path.join(BASE, "figures/output"))
os.makedirs(OUTDIR, exist_ok=True)
UKB = os.environ.get("HMC_UKB_RES", os.path.join(BASE, "03UKB/05_ukb400k/results"))  # Dec 2026 ~446k REGENIE run

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, manhattan_plot, PRIMARY, NEUTRAL, THRESHOLD
set_style()

# %%
# ---- data ----
df = pd.read_csv(
    os.path.join(UKB, "bmi_peaks_annotated.tsv"), sep="\t")
df["chr"] = pd.to_numeric(df["chr"], errors="coerce")
df = df.dropna(subset=["chr", "pos"]).copy()
df["chr"] = df["chr"].astype(int)
df["nlogp"] = -np.log10(df["p_meta"].clip(lower=1e-300))
df["chr_str"] = "chr" + df["chr"].astype(str)
df["pval"] = df["p_meta"].clip(lower=1e-300)
df = df.sort_values(["chr", "pos"]).reset_index(drop=True)
sig = df[df["sig_bonf"]]
ns = df[~df["sig_fdr"]]   # "not significant" = FDR >= 0.05 (as in 06_relevance.R / the text)
print(f"n = {len(df)}, Bonferroni sig = {len(sig)}")

# %%
########################################################################
#   Figure 4A: Manhattan of predicted-5hmC ~ BMI
#              (chromosome greys; Bonferroni peaks highlighted in darkblue)
########################################################################
fig, ax = plt.subplots(figsize=(6.5, 3))
manhattan_plot(df, genome="hg38", chrom_col="chr_str", pos_col="pos",
               pval_col="pval", ax=ax, rasterized=True)
if len(sig):
    manhattan_plot(sig, genome="hg38", chrom_col="chr_str", pos_col="pos",
                   pval_col="pval", colors=[PRIMARY], alpha=.9, s=12,
                   ax=ax, rasterized=True, set_ticks=False)
# both calls set ylim to the data they were given; restore the full-data range
# so the non-significant background points are not clipped at the threshold.
ymax = df["nlogp"].max()
ax.set_ylim(-ymax * 0.02, ymax * 1.03)
ax.axhline(-np.log10(0.05 / len(df)), ls="--", color=THRESHOLD, lw=.8)
ax.set_xlabel("Chromosome"); ax.set_ylabel("−log₁₀ p (BMI)")
ax.set_title("Predicted 5hmC ~ BMI in UK Biobank")
fig.savefig(os.path.join(OUTDIR, "4a_bmi_manhattan.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure 4A ended -----------------------------

# %%
########################################################################
#   Figure 4B: ECDF of distance to nearest BMI GWAS SNP
#              (Bonferroni-significant vs non-significant peaks)
########################################################################
fig, ax = plt.subplots(figsize=(3.4, 3))
for label, sub, col in [("Bonferroni sig", df[df["sig_bonf"]], PRIMARY),
                        ("Not significant (FDR ≥ 0.05)", ns, NEUTRAL)]:
    x = np.sort(sub["dist_nearest_bmi"].dropna().values) / 1e3  # kb
    y = np.arange(1, len(x) + 1) / len(x)
    ax.step(x, y, where="post", label=label, color=col)
ax.set_xscale("log")
ax.set_xlabel("Distance to nearest BMI GWAS SNP (kb)")
ax.set_ylabel("Cumulative fraction of peaks")
ax.legend()
u, p = stats.mannwhitneyu(sig["dist_nearest_bmi"].dropna(),
                          ns["dist_nearest_bmi"].dropna())
ax.set_title(f"Wilcoxon p = {p:.1e}")
fig.savefig(os.path.join(OUTDIR, "4b_bmi_distance_ecdf.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure 4B ended -----------------------------

# %%
########################################################################
#   Figure 4C: permutation — % of sig peaks within 100 kb of a BMI SNP
#              vs random draws of tested peaks
########################################################################
within = 100e3
# null = random draws of the same number of non-significant (FDR >= 0.05) peaks, as in
# 06_relevance.R and 03UKB/04_multi_trait (the 4.4-fold in the text / Table S3)
pool = ns["dist_nearest_bmi"].dropna().values
obs_frac = (sig["dist_nearest_bmi"] <= within).mean()
rng = np.random.default_rng(0)
null = np.array([(rng.choice(pool, len(sig), replace=False) <= within).mean()
                 for _ in range(20000)])
perm_p = (np.sum(np.array(null) >= obs_frac) + 1) / (len(null) + 1)
fig, ax = plt.subplots(figsize=(3.2, 3))
ax.hist(null, bins=40, color=PRIMARY, alpha=.6)
ax.axvline(obs_frac, color=THRESHOLD)
ax.set_xlabel("Fraction within 100 kb of a BMI SNP")
ax.set_ylabel("Permutations")
fold = obs_frac / null.mean()
print(f"5C: observed {obs_frac:.3f}, null mean {null.mean():.3f}, fold {fold:.2f}, perm p {perm_p:.1e}")
ax.set_title(f"observed = {obs_frac:.2f}, {fold:.1f}-fold (perm p = {perm_p:.0e})")
fig.savefig(os.path.join(OUTDIR, "4c_bmi_permutation.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure 4C ended -----------------------------
