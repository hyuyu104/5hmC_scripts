# %%
# Figure S5 — ADSP secondary endpoints: predicted 5hmC vs tau/pTau/cognition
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

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, NEUTRAL
set_style()

# %%
# ---- data ----
# assoc_all.tsv: peak_id, beta_meta, se_meta, z_meta, p_meta, n_studies, n_total, pheno
# ROSMAP participants (ROS, MAP-Rush cohorts) removed: 02ADSP/06_exclude_rosmap (2026-11-10)
allres = pd.read_csv(
    os.path.join(BASE, "02ADSP/06_exclude_rosmap/results/assoc_all.tsv"), sep="\t")
TITLE = {"Tau_RAW": "CSF total tau", "pTau_RAW": "CSF pTau", "PHC_MEM": "Memory",
         "PHC_EXF": "Executive function", "PHC_LAN": "Language"}
SECONDARY = ["Tau_RAW", "pTau_RAW", "PHC_MEM", "PHC_EXF", "PHC_LAN"]
allres = allres[allres["pheno"].isin(SECONDARY)].copy()
allres["nlogp"] = -np.log10(allres["p_meta"].clip(lower=1e-300))
print(allres.groupby("pheno")["peak_id"].count())

# %%
########################################################################
#   Figure S5: per-endpoint QQ of predicted-5hmC association p-values
########################################################################
phenos = [p for p in SECONDARY if p in allres["pheno"].unique()]
fig, axes = plt.subplots(1, len(phenos), figsize=(2.4 * len(phenos), 2.6))
for ax, ph in zip(np.atleast_1d(axes), phenos):
    d = allres[allres["pheno"] == ph]
    obs = np.sort(d["nlogp"].values)[::-1]
    exp = -np.log10((np.arange(1, len(obs) + 1) - 0.5) / len(obs))
    ax.scatter(exp, obs, s=5, color=NEUTRAL)
    ax.axline((0, 0), slope=1, ls="--", color="grey", lw=.8)
    lam = np.median(d["z_meta"] ** 2) / stats.chi2.ppf(0.5, 1)
    ax.set_title(f"{TITLE[ph]} (n={int(d['n_total'].max()):,}; λ={lam:.2f})", fontsize=9)
    ax.set_xlabel("Expected −log₁₀p"); ax.set_ylabel("Observed −log₁₀p")
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "S5_adsp_secondary_qq.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure S5 ended -----------------------------
