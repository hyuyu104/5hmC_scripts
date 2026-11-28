# %%
# Figure S5 (NEW, Nov 2026) — robustness of the 5WAS across six AD GWAS (ROSMAP LD panel)
#   A: heatmap of signed -log10 ACAT-O p (sign = Z of the lead, i.e. smallest-p, OTTERS
#      model, as in direction_peaks_rosmap.tsv / the "34/35 same sign" text) for every peak that is
#      FDR < 0.05 in at least one GWAS (union, n = 54), ordered by genomic position;
#      dot = FDR < 0.05 in that GWAS; bold row label = one of the 35 primary (ADRD2026) hits
#   B: per-GWAS number of FDR / Bonferroni peaks with lambda_GC
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
OUTDIR = os.environ.get("HMC_PLOT_OUT", os.path.join(BASE, "figures/output"))
os.makedirs(OUTDIR, exist_ok=True)

try:
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
except NameError:  # interactive cell run
    sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, peak_label, PRIMARY, ACCENT
set_style()

PANEL = "rosmap"
GWAS = ["ADRD2026_all", "ADRD2026_noProxy", "AD2026_noBiobank", "Bellenguez2022",
        "Wightman2021_noUKB", "Wightman2021"]
GLAB = {"ADRD2026_all": "ADRD2026\n(primary)", "ADRD2026_noProxy": "ADRD2026\nno proxy",
        "AD2026_noBiobank": "AD2026\nno biobank", "Bellenguez2022": "Bellenguez\n2022",
        "Wightman2021_noUKB": "Wightman\n2021 no UKB", "Wightman2021": "Wightman\n2021"}
CAP = 10   # colour scale saturates at |signed -log10 p| = 10

# %%
# ---- data ----
R = os.path.join(BASE, "04SummStats/07_results/results")
res = pd.read_csv(os.path.join(R, "all_twas_results.tsv"), sep="\t")
res = res[(res["panel"] == PANEL) & res["gwas"].isin(GWAS)].copy()
dl = pd.read_csv(os.path.join(R, f"direction_long_{PANEL}.tsv"), sep="\t")
res = res.merge(dl[["peak_id", "gwas", "z_lead"]].rename(columns={"z_lead": "z"}),
                on=["peak_id", "gwas"], how="left")
res["slogp"] = np.sign(res["z"]) * (-np.log10(res["p_omni"].clip(lower=1e-300)))

union = res.loc[res["fdr"] < 0.05, "peak_id"].unique()
primary = set(res.loc[(res["gwas"] == "ADRD2026_all") & (res["fdr"] < 0.05), "peak_id"])
pos = (res.drop_duplicates("peak_id").set_index("peak_id")
          .loc[union, ["chr_num", "peak_start"]].sort_values(["chr_num", "peak_start"]))
order = pos.index.tolist()
S = res.pivot(index="peak_id", columns="gwas", values="slogp").loc[order, GWAS]
F = res.pivot(index="peak_id", columns="gwas", values="fdr").loc[order, GWAS] < 0.05

anno = pd.read_csv(os.path.join(BASE, "data/ROSMAP/hmc_gene_annotation.txt"), sep="\t")
gmap = anno.drop_duplicates("peak_id").set_index("peak_id")["gene_name"]
def _rl(p, c, s):
    l = peak_label(p, gmap.get(p), c, s)
    return l if l.startswith("chr") else f"{l}  {int(c)}:{s / 1e6:.2f}"
rlab = [_rl(p, c, s) for p, (c, s) in zip(order, pos.values)]

# sign consistency across the 6 GWAS among the primary hits
sg = np.sign(S.loc[[p for p in order if p in primary]])
n_cons = (sg.nunique(axis=1) == 1).sum()
print(f"union peaks = {len(order)}; primary hits = {len(primary)}; "
      f"same sign in all 6 GWAS = {n_cons}/{len(primary)}; "
      f"FDR in all 6 = {(F.loc[list(primary)].sum(axis=1) == 6).sum()}")

# %%
########################################################################
#   Figure S5a: signed -log10 p heatmap (union of FDR peaks x 6 GWAS)
########################################################################
fig, ax = plt.subplots(figsize=(4.6, 0.17 * len(order) + 1.4))
# pcolormesh (vector cells): an imshow bitmap gets smoothed/blurred by SVG viewers
im = ax.pcolormesh(np.arange(len(GWAS) + 1) - 0.5, np.arange(len(order) + 1) - 0.5,
                   np.ma.masked_invalid(S.clip(-CAP, CAP).values), cmap="RdBu_r",
                   norm=TwoSlopeNorm(vcenter=0, vmin=-CAP, vmax=CAP), edgecolors="none")
ax.set_xlim(-0.5, len(GWAS) - 0.5); ax.set_ylim(len(order) - 0.5, -0.5)
yy, xx = np.where(F.values)
ax.scatter(xx, yy, s=6, color="black", linewidth=0)
miss = np.where(S.isna().values)
ax.scatter(miss[1], miss[0], s=10, marker="x", color="0.5", linewidth=.6)
ax.set_xticks(range(len(GWAS)))
ax.set_xticklabels([GLAB[g].replace("\n", " ") for g in GWAS], fontsize=7)
ax.xaxis.tick_top()
# rotated: the 2-line horizontal headers ran into each other
plt.setp(ax.get_xticklabels(), rotation=40, ha="left", rotation_mode="anchor")
ax.set_yticks(range(len(order))); ax.set_yticklabels(rlab, fontsize=6.5)
for t, p in zip(ax.get_yticklabels(), order):
    if p in primary:
        t.set_fontweight("bold")
# thin separators between chromosomes
chrs = pos["chr_num"].values
for i in np.where(np.diff(chrs) != 0)[0]:
    ax.axhline(i + 0.5, color="white", lw=1.2)
cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03, shrink=0.35, anchor=(0, 1))
cb.set_label("sign(lead-model Z) × −log₁₀ p\n(capped at ±10)", fontsize=7)
cb.ax.tick_params(labelsize=7)
ax.text(0.0, -0.008, f"• FDR < 0.05; bold = primary hit; × = peak not tested\n"
        f"{n_cons}/{len(primary)} primary hits same sign in all six GWAS",
        transform=ax.transAxes, fontsize=7, ha="left", va="top")
fig.savefig(os.path.join(OUTDIR, "S5a_cross_gwas_heatmap.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S5a_cross_gwas_heatmap.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S5a ended ----------------------------

# %%
########################################################################
#   Figure S5b: hits per GWAS (FDR / Bonferroni) and lambda_GC
########################################################################
summ = pd.read_csv(os.path.join(R, "cross_gwas_summary.tsv"), sep="\t")
summ = summ[summ["panel"] == PANEL].set_index("gwas").loc[GWAS]
fig, ax = plt.subplots(figsize=(3.6, 2.6))
x = np.arange(len(GWAS)); w = 0.38
ax.bar(x - w / 2, summ["n_fdr05"], w, color=PRIMARY, label="FDR < 0.05")
ax.bar(x + w / 2, summ["n_bonf05"], w, color=ACCENT, label="Bonferroni")
for i, (f, l) in enumerate(zip(summ["n_fdr05"], summ["lambda_gc"])):
    ax.text(i, f + 0.8, f"λ={l:.2f}", ha="center", va="bottom", fontsize=6.5)
ax.set_xticks(x)
ax.set_xticklabels([GLAB[g].replace("\n", " ") for g in GWAS], fontsize=7,
                   rotation=35, ha="right", rotation_mode="anchor")
ax.set_ylabel("Significant peaks")
ax.set_ylim(0, summ["n_fdr05"].max() * 1.2)
ax.legend(fontsize=7, loc="upper right")
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "S5b_cross_gwas_counts.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S5b_cross_gwas_counts.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S5b ended ----------------------------
