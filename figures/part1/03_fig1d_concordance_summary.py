# %%
# Figure 1D — predicted-vs-observed association concordance across AD phenotypes,
# restricted to well-predicted peaks (mean CV-R2 > 0.5). Horizontal bar of
# Spearman rho of -log10p (predicted vs observed) per phenotype.
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt

BASE = "<PROJECT_DIR>"
OUTDIR = os.path.join(BASE, "figures/output")
os.makedirs(OUTDIR, exist_ok=True)

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, PRIMARY
set_style()

CV_CUTOFF = 0.5
PHENO_LABEL = {
    "gpath": "Global AD pathology", "amyloid": "Amyloid load",
    "amylsqrt": "√-amyloid", "tangles": "NFT density",
    "cts_mmse30_lv": "MMSE (last visit)", "braaksc": "Braak stage",
    "ceradsc": "CERAD score", "cogdx": "Cognitive dx",
    "dcfdx_lv": "Dementia (last visit)", "ad_nia_aa": "NIA-AA AD dx",
}

# %%
# ---- data ----
# meta_results.tsv: peak_id, ..., p_meta, hmc_type in {predicted, observed}, phenotype
# mean_cv_R2 per peak from the OTTERS benchmark table (rosmap panel, 1 row/peak).
meta = pd.read_csv(
    os.path.join(BASE, "01ENModel/04_verify_assoc/results/meta_results.tsv"), sep="\t")
cv = pd.read_csv(
    os.path.join(BASE, "04SummStats/04_benchmark/results/concordance_best_per_peak.tsv"),
    sep="\t")
cv = cv[cv["panel"] == "rosmap"][["peak_id", "mean_cv_R2"]].drop_duplicates("peak_id")

meta["nlogp"] = -np.log10(meta["p_meta"].clip(lower=1e-300))
wide = (meta.pivot_table(index=["phenotype", "peak_id"], columns="hmc_type",
                         values="nlogp").reset_index()
        .merge(cv, on="peak_id", how="left"))

# Spearman rho per phenotype among well-predicted peaks (CV-R2 > cutoff)
sub = wide[wide["mean_cv_R2"] > CV_CUTOFF]
rows = []
for ph, g in sub.groupby("phenotype"):
    g = g.dropna(subset=["observed", "predicted"])
    rho, p = stats.spearmanr(g["observed"], g["predicted"], nan_policy="omit")
    rows.append({"phenotype": ph, "spearman_rho": rho, "p_value": p, "n_peaks": len(g)})
corr = pd.DataFrame(rows)
corr["label"] = corr["phenotype"].map(PHENO_LABEL).fillna(corr["phenotype"])
corr = corr.sort_values("spearman_rho", ascending=True)
N = int(corr["n_peaks"].iloc[0])
print(corr[["label", "spearman_rho", "p_value", "n_peaks"]].to_string(index=False))

# %%
########################################################################
#   Figure 1D: bar chart of Spearman rho (predicted vs observed -log10p)
#              per phenotype, well-predicted peaks (CV-R2 > 0.5)
########################################################################
def _stars(pv):
    return "***" if pv < 1e-3 else "**" if pv < 1e-2 else "*" if pv < 0.05 else "n.s."


fig, ax = plt.subplots(figsize=(3.6, 3))
ax.barh(corr["label"], corr["spearman_rho"], color=PRIMARY)
# significance of each Spearman correlation (YL: indicate significance with */**)
xmax = corr["spearman_rho"].max()
for y, (rho_i, pv_i) in enumerate(zip(corr["spearman_rho"], corr["p_value"])):
    ax.text(rho_i + xmax * 0.02, y, _stars(pv_i), va="center", ha="left", fontsize=8)
ax.set_xlim(right=xmax * 1.18)
ax.set_xlabel("Spearman ρ\n(predicted vs observed −log₁₀ p)")
ax.set_title(f"Concordance across AD phenotypes\n(CV R² > {CV_CUTOFF}, n = {N} peaks)")
ax.spines[["top", "right"]].set_visible(False)
# significance key (*** p<1e-3, ** p<1e-2, * p<0.05)
# (placed under the x label; inside the axes it collided with the last bar's stars)
ax.text(1.0, -0.30, "*** p < 10⁻³   ** p < 10⁻²   * p < 0.05", transform=ax.transAxes,
        ha="right", va="top", fontsize=6.5, color="0.4")
fig.savefig(os.path.join(OUTDIR, "1d_concordance_summary.svg"),
            bbox_inches="tight", transparent=True)
# also a PDF (vector; opens directly in macOS Preview, unlike SVG)
fig.savefig(os.path.join(OUTDIR, "1d_concordance_summary.pdf"),
            bbox_inches="tight")
fig.savefig(os.path.join(OUTDIR, "1d_concordance_summary.png"), dpi=200,
            bbox_inches="tight")
# ------------------------ Figure 1D ended -----------------------------
