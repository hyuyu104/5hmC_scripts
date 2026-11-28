# %%
# Figure 1B — CV-R2 distribution of genetically predictable 5hmC peaks
import os
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns

plt.rcParams["legend.frameon"] = False
plt.rcParams["font.size"] = 10
plt.rcParams["legend.fontsize"] = 10
plt.rcParams["legend.title_fontsize"] = 10
plt.rcParams["axes.titlesize"] = 10
plt.rcParams["axes.labelsize"] = 10
plt.rcParams["xtick.labelsize"] = 10
plt.rcParams["ytick.labelsize"] = 10

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
OUTDIR = os.environ.get("HMC_PLOT_OUT", os.path.join(BASE, "figures/output"))
os.makedirs(OUTDIR, exist_ok=True)

# %%
# ---- data ----
peaks = pd.read_csv(
    os.path.join(BASE, "01ENModel/02b_EN_ROSMAP/results/summary/all_peaks_cv_r2.tsv"),
    sep="\t",
)
peaks["selected"] = peaks["mean_cv_R2"] > 0.1
sel = peaks[peaks["selected"]]
print(f"n peaks total = {len(peaks)}, n selected = {len(sel)}")
print("CV-R2 (selected): median = %.3f  IQR = %.3f-%.3f"
      % (sel["mean_cv_R2"].median(),
         sel["mean_cv_R2"].quantile(.25), sel["mean_cv_R2"].quantile(.75)))

# %%
########################################################################
#   Figure 1B: distribution of CV-R2 for selected peaks
#              (step histogram + boxplot with summary stats)
########################################################################
fig, axes = plt.subplots(2, 1, figsize=(5, 4),
                         height_ratios=[5, 1], sharex=True)
sns.histplot(sel["mean_cv_R2"], ax=axes[0], element="step",
             color="darkblue", alpha=0.1)
axes[1].set(xlabel="CV R²")
axes[0].set_title("CV R² of predictable peaks", fontsize=14)
sns.boxplot(sel["mean_cv_R2"], ax=axes[1], fill=False,
            color="k", orient="h")
lab = "\n".join([f"{k} = {v:.2f}" for k, v in sel["mean_cv_R2"].agg(
    ["mean", "median", "max"]).items()])
axes[0].text(0.95, 0.95, lab, transform=axes[0].transAxes,
             ha="right", va="top")
fig.savefig(os.path.join(OUTDIR, "1b_cvr2_distribution.svg"),
            bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "1b_cvr2_distribution.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 1B ended -----------------------------
