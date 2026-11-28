# %%
# Figure 1A — genome-wide distribution of genetically predictable 5hmC peaks
#             (Manhattan of CV-R²; selected peaks highlighted in PRIMARY)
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

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from style import set_style, manhattan_plot, PRIMARY
set_style()

# %%
# ---- data ----
peaks = pd.read_csv(
    os.path.join(BASE, "01ENModel/02b_EN_ROSMAP/results/summary/all_peaks_cv_r2.tsv"),
    sep="\t")
herit = pd.read_csv(
    os.path.join(BASE, "01ENModel/01_heritability/results/summary/heritability_all_results.tsv"),
    sep="\t")
# chr_str / peak_start / peak_end come from the heritability table
peaks_herit = peaks.merge(herit.drop(columns="chr_num"), on="peak_id")
peaks_herit["pos"] = (peaks_herit["peak_start"] + peaks_herit["peak_end"]) // 2
# encode CV-R² as a pseudo p-value so manhattan_plot's -log10 axis == CV-R²
peaks_herit["pval"] = 10 ** (-peaks_herit["mean_cv_R2"])
print(f"n peaks total = {len(peaks_herit)}, "
      f"n selected (CV-R² >= 0.1) = {(peaks_herit['mean_cv_R2'] >= 0.1).sum()}")

# %%
########################################################################
#   Figure 1A: Manhattan of CV-R² (selected peaks in PRIMARY)
########################################################################
fig, ax = plt.subplots(figsize=(14, 3))
manhattan_plot(peaks_herit, genome="hg38", chrom_col="chr_str",
               ax=ax, rasterized=True)
manhattan_plot(peaks_herit[peaks_herit["mean_cv_R2"] >= 0.1], genome="hg38",
               chrom_col="chr_str", colors=[PRIMARY], ax=ax, rasterized=True)
ax.axhline(0.1, color="k", linestyle="--", alpha=.5,
           lw=3, label="CV R² = 0.1")
ax.set(ylim=(0, 1), ylabel="CV R²")
ax.set_title("Genetically predictable 5hmC peak distribution", fontsize=14)
ax.legend(loc="upper right")
fig.savefig(os.path.join(OUTDIR, "1a_manhattan.svg"), bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "1a_manhattan.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 1A ended -----------------------------
