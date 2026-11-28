# %%
# Figure S3 — OTTERS summary-stat models reproduce the individual-level EN models
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns

BASE = "<PROJECT_DIR>"
OUTDIR = os.path.join(BASE, "figures/output")
os.makedirs(OUTDIR, exist_ok=True)

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, PRIMARY, ACCENT, NEUTRAL
set_style()

# %%
# ---- data ----
bdir = os.path.join(BASE, "04SummStats/04_benchmark/results")
# concordance_best_per_peak.tsv: panel, peak_id, best_model, impute_r2, mean_cv_R2
best = pd.read_csv(os.path.join(bdir, "concordance_best_per_peak.tsv"), sep="\t")
# concordance_r2.tsv: panel, model, spearman_vs_cvR2, median_impute_r2, ott_pass, n_peaks
conc = pd.read_csv(os.path.join(bdir, "concordance_r2.tsv"), sep="\t")
print(conc.to_string(index=False))

# %%
########################################################################
#   Figure S3a: OTTERS best-model impute-R2 vs EN CV-R2 (ROSMAP panel)
########################################################################
d = best[best["panel"] == "rosmap"]
rho, p = stats.spearmanr(d["mean_cv_R2"], d["impute_r2"])
fig, ax = plt.subplots(figsize=(3.2, 3))
ax.scatter(d["mean_cv_R2"], d["impute_r2"], s=5, alpha=.4, color=PRIMARY)
ax.axline((0, 0), slope=1, ls="--", lw=.8, color=NEUTRAL)
ax.set_xlabel("EN CV-R²")
ax.set_ylabel("OTTERS in-sample impute-R²")
ax.set_title(f"ROSMAP panel (ρ = {rho:.2f})")
fig.savefig(os.path.join(OUTDIR, "S3a_otters_vs_en.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure S3a ended ----------------------------

# %%
########################################################################
#   Figure S3b: Spearman(impute-R2 vs CV-R2) per model x panel
########################################################################
piv = conc.pivot(index="model", columns="panel", values="spearman_vs_cvR2")
piv = piv.rename(columns={"1kg_eur": "1000G EUR", "rosmap": "ROSMAP"})
bar_colors = ([PRIMARY, ACCENT, NEUTRAL, "0.4"] * (piv.shape[1] // 4 + 1))[:piv.shape[1]]
fig, ax = plt.subplots(figsize=(3.4, 3))
piv.plot.bar(ax=ax, color=bar_colors)
ax.set_ylabel("Spearman vs CV-R²")
ax.set_xlabel("OTTERS model")
ax.set_title("Concordance by model and LD panel")
ax.set_ylim(0, 1.0)
plt.setp(ax.get_xticklabels(), rotation=30, ha="right", rotation_mode="anchor")
# legend outside (inside it sat on the SDPR bars)
ax.legend(title="LD panel", fontsize=8, title_fontsize=8, loc="upper left",
          bbox_to_anchor=(1.01, 1.0))
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "S3b_otters_concordance_by_model.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure S3b ended ----------------------------
