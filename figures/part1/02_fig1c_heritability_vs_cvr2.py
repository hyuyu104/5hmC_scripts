# %%
# Figure 1C — local SNP heritability vs CV-R2 (predictability tracks cis-heritability)
import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import linregress
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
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
    sep="\t")
peaks["selected"] = peaks["mean_cv_R2"] > 0.1
herit = pd.read_csv(
    os.path.join(BASE, "01ENModel/01_heritability/results/summary/heritability_all_results.tsv"),
    sep="\t")
# one-sided p that h2>0 for each scale
for scale in ["local", "chr", "genome"]:
    herit[f"{scale}.pval"] = stats.norm.sf(herit[f"h2_{scale}_all"] / herit[f"se_{scale}_all"])
df = peaks.merge(herit.drop(columns="chr_num"), on="peak_id")

sel = df[df["selected"]].dropna(subset=["h2_local_all", "mean_cv_R2"])
rho, p = stats.spearmanr(sel["h2_local_all"], sel["mean_cv_R2"])
r_pear, p_pear = stats.pearsonr(sel["mean_cv_R2"], sel["h2_local_all"])
n_sig = int((sel["local.pval"] < 0.05).sum())


def _pfmt(pv):
    # avoid the uninformative "p = 0.00e+00" for astronomically small p
    if not np.isfinite(pv) or pv < 1e-300:
        return "p < 1e-300"
    return f"p = {pv:.1e}"
print(f"selected peaks: n={len(sel)}, local h2 nominally sig (p<0.05) = {n_sig}")
print(f"median local h2 selected = {sel['h2_local_all'].median():.3f}  "
      f"non-selected = {df[~df['selected']]['h2_local_all'].median():.3f}")
print(f"Spearman(h2_local, CV-R2) among selected: rho={rho:.3f}, p={p:.2e}")

herit_dir = f"{BASE}/01ENModel/01_heritability/results"
herit = pd.read_csv(os.path.join(herit_dir, "summary/heritability_all_results.tsv"), sep="\t")
assert set(peaks["peak_id"]) == set(herit["peak_id"]), "Peak IDs in peaks and heritability results do not match"
for scale in ["local", "chr", "genome"]:
    herit[f"{scale}.pval"] = 1 - stats.norm.cdf(herit[f"h2_{scale}_all"]/herit[f"se_{scale}_all"])
peaks_herit = peaks.merge(herit.drop(columns="chr_num"), on="peak_id")

df = peaks_herit.dropna(subset=["mean_cv_R2", "h2_local_all"])
df = df[df["local.pval"] < 0.05]  # significant local heritability
df = df[(df["h2_local_all"] <= 1) & (df["h2_local_all"] >= 0)]

lr_res = linregress(df["mean_cv_R2"], df["h2_local_all"])

# %%
########################################################################
#   Figure 1C: local h2 vs CV-R2 scatter (selected peaks), Spearman rho
#   (ALT panel available: pie of % peaks with significant local h2 using
#    df['local.pval'] < 0.05, split by 'selected')
########################################################################
cmap = sns.color_palette("gray_r", as_cmap=True)

cmap_truncated = LinearSegmentedColormap.from_list(
    "grey_truncated",
    cmap(np.linspace(0.2, 0.7, 256))
)

fig, ax = plt.subplots(figsize=(4, 4))
sns.scatterplot(df, x="mean_cv_R2", y="h2_local_all", linewidth=0,
                color=cmap_truncated(0), rasterized=True, alpha=.7, s=10)
sns.histplot(df, x="mean_cv_R2", y="h2_local_all", bins=50, 
             cmap=cmap_truncated, pthresh=0.06, ax=ax)
sns.regplot(df, x="mean_cv_R2", y="h2_local_all", scatter=False, ax=ax)
ax.fill_between([0.1, 1], [0, 0], [1, 1], alpha=0.1, color="gray")
ax.plot([0, 1], [0, 1], color="k", alpha=.7, 
        linestyle="--", label="y = x")
ax.set(xlim=(0, 1), ylim=(0, 1))
lab = f"Slope = {lr_res.slope:.3f}" + "\n" \
    + f"Pearson r = {lr_res.rvalue:.3f}" + "\n" \
    + f"P-value < 1e-300"
ax.text(0.95, 0.05, lab, ha="right", va="bottom")
ax.set(xlabel=r"CV R$^2$", ylabel="Local heritability")
ax.set_title(f"{df.shape[0]} 5hmC peaks with\nsignificant local heritability",
             fontsize=14)
ax.legend(loc="upper left")
# bbox_inches="tight": the y-label was clipped at the left edge without it
fig.savefig(os.path.join(OUTDIR, "1c_h2_vs_cvr2.svg"), bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "1c_h2_vs_cvr2.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 1C ended -----------------------------
