# %%
# Figure S2 — how predicted-vs-observed concordance scales with model quality.
#   (a) density scatter of the most correlated trait at four CV-R2 cutoffs
#   (b) grouped bar of Spearman rho for all 10 phenotypes at each cutoff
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
from style import set_style, DENSITY_CMAP, PRIMARY
set_style()

CUTS = [0.1, 0.2, 0.3, 0.5]          # strict lower bounds on mean CV-R2
PHENO_ORDER = ["gpath", "amyloid", "amylsqrt", "tangles", "cts_mmse30_lv",
               "braaksc", "ceradsc", "cogdx", "dcfdx_lv", "ad_nia_aa"]
PHENO_LABEL = {
    "gpath": "Global AD pathology", "amyloid": "Amyloid load",
    "amylsqrt": "√-amyloid", "tangles": "NFT density",
    "cts_mmse30_lv": "MMSE (last visit)", "braaksc": "Braak stage",
    "ceradsc": "CERAD score", "cogdx": "Cognitive dx",
    "dcfdx_lv": "Dementia (last visit)", "ad_nia_aa": "NIA-AA AD dx",
}

# %%
# ---- data ----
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


def rho_n(ph, cut):
    d = wide[(wide["phenotype"] == ph) & (wide["mean_cv_R2"] > cut)].dropna(
        subset=["observed", "predicted"])
    return stats.spearmanr(d["observed"], d["predicted"], nan_policy="omit")[0], len(d)


# rho table: phenotype x cutoff
rho_tbl = pd.DataFrame(
    {cut: {ph: rho_n(ph, cut)[0] for ph in PHENO_ORDER} for cut in CUTS})
TOP = rho_tbl[CUTS[-1]].idxmax()      # most correlated trait at the tightest cutoff
print("most correlated trait at >0.5:", TOP)
print(rho_tbl.round(3).to_string())


def density_color(x, y):
    xy = np.vstack([x, y])
    z = stats.gaussian_kde(xy)(xy)
    order = z.argsort()
    return x.values[order], y.values[order], z[order]


# %%
########################################################################
#   Figure S2: (a) 4 density scatters of the top trait across CV-R2 cutoffs
#              (b) wide grouped bar of rho for all 10 phenotypes x 4 cutoffs
########################################################################
palette = sns.color_palette("pastel", len(PHENO_ORDER))

fig = plt.figure(figsize=(11, 6))
gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.05], hspace=0.5, wspace=0.35)

# --- (a) density scatters of TOP trait, one per cutoff ---
for j, cut in enumerate(CUTS):
    ax = fig.add_subplot(gs[0, j])
    d = wide[(wide["phenotype"] == TOP) & (wide["mean_cv_R2"] > cut)].dropna(
        subset=["observed", "predicted"])
    rho, _ = stats.spearmanr(d["observed"], d["predicted"], nan_policy="omit")
    xs, ys, zs = density_color(d["observed"], d["predicted"])
    ax.scatter(xs, ys, c=zs, cmap=DENSITY_CMAP, s=8, linewidth=0)
    # y = x reference line (YL: shows whether predicted p-values are less significant)
    lo = float(min(xs.min(), ys.min())); hi = float(max(xs.max(), ys.max()))
    ax.plot([lo, hi], [lo, hi], ls="--", color="0.4", lw=.8, zorder=0)
    ax.set_title(f"CV-R² > {cut}", fontsize=10)
    ax.annotate(f"ρ = {rho:.2f}\nn = {len(d)}", xy=(0.04, 0.96),
                xycoords="axes fraction", ha="left", va="top",
                fontsize=9, color=PRIMARY)
    ax.set_xlabel("Observed −log₁₀p")
    if j == 0:
        ax.set_ylabel("Predicted −log₁₀p")
    ax.spines[["top", "right"]].set_visible(False)
fig.text(0.5, 0.99, f"{PHENO_LABEL.get(TOP, TOP)}: concordance vs model quality",
         ha="center", va="top", fontsize=10)

# --- (b) grouped bar: 4 cutoff groups, 10 phenotype bars each ---
axb = fig.add_subplot(gs[1, :])
n_ph = len(PHENO_ORDER)
group_x = np.arange(len(CUTS))
bar_w = 0.8 / n_ph
for i, ph in enumerate(PHENO_ORDER):
    offs = (i - (n_ph - 1) / 2) * bar_w
    axb.bar(group_x + offs, rho_tbl.loc[ph, CUTS].values, width=bar_w,
            color=palette[i], edgecolor="none", label=PHENO_LABEL.get(ph, ph))
axb.set_xticks(group_x)
axb.set_xticklabels([f"CV-R² > {c}" for c in CUTS])
axb.set_ylabel("Spearman ρ\n(predicted vs observed −log₁₀ p)")
axb.axhline(0, color="0.6", lw=0.6)
axb.spines[["top", "right"]].set_visible(False)
axb.legend(ncol=5, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 1.18),
           columnspacing=1.0, handlelength=1.0)

fig.savefig(os.path.join(OUTDIR, "S2_concordance_by_cvr2.svg"),
            bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "S2_concordance_by_cvr2.png"), dpi=200, bbox_inches="tight")
# ------------------------ Figure S2 ended -----------------------------
