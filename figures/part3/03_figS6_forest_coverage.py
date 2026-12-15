# %%
# Figure S6 — UKB top-BMI-peak forest + per-peak liftover coverage QC
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
import seaborn as sns

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
OUTDIR = os.environ.get("HMC_PLOT_OUT", os.path.join(BASE, "figures/output"))
UKB = os.environ.get("HMC_UKB_RES", os.path.join(BASE, "03UKB/05_ukb400k/results"))  # Dec 2026 ~446k REGENIE run
os.makedirs(OUTDIR, exist_ok=True)

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, PRIMARY, THRESHOLD, NEUTRAL
set_style()

# %%
# ---- data ----
df = pd.read_csv(
    os.path.join(UKB, "bmi_peaks_annotated.tsv"), sep="\t")
cov = pd.read_csv(
    os.path.join(BASE, "03UKB/00_liftover/results/peak_coverage.tsv"), sep="\t")

# %%
########################################################################
#   Figure S6a: forest of meta effect at top BMI peaks (by |z|)
########################################################################
top = df.reindex(df["z_meta"].abs().sort_values().index).tail(20)
# no host gene -> peak ID alone (was "C16P065749 (C16P065749)")
lab = np.where(top["gene_name"].isna(), top["peak_id"],
               top["gene_name"].astype(str) + " (" + top["peak_id"] + ")")
fig, ax = plt.subplots(figsize=(3.6, 4))
ax.errorbar(top["beta_meta"], lab, xerr=1.96 * top["se_meta"], fmt="o", capsize=2,
            color=PRIMARY)
ax.axvline(0, ls="--", lw=.8, color=NEUTRAL)
ax.set_xlabel("BMI effect (SD per SD of\npredicted 5hmC; β ± 95% CI)")
ax.set_title("Top UKB BMI peaks")
fig.savefig(os.path.join(OUTDIR, "S6a_bmi_forest.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure S6a ended ----------------------------

# %%
########################################################################
#   Figure S6b: liftover coverage QC — fraction of model weight retained
########################################################################
fig, ax = plt.subplots(figsize=(3.2, 3))
ax.hist(cov["frac_weight_used"], bins=40, color=PRIMARY, alpha=.7)
ax.axvline(0.5, ls="--", color=THRESHOLD, lw=.8)
ax.set_xlabel("Fraction of model |coefficient| weight\nretained after hg38→hg19 liftover")
ax.set_ylabel("Number of peaks")
ax.set_title(f"hg38→hg19 coverage (n = {len(cov)})")
fig.savefig(os.path.join(OUTDIR, "S6b_liftover_coverage.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure S6b ended ----------------------------
