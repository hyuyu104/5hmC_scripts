# %%
# Figure S4 — 5WAS sensitivity analysis using the 1000G EUR LD panel (inflated)
#   primary GWAS = ADRD2026 consensus (GCST90704646); was Bellenguez2022 before Nov 2026
#   A: Manhattan (1000G panel)   B: QQ (1000G panel)
#   C: mirror plot ROSMAP panel (up) vs 1000G panel (down); FDR in both = red
#   -log10 p is capped at CAP (ACAT-O returns p = 0, i.e. < 1e-16, at APOE/PICALM/MS4A6E)
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
OUTDIR = os.environ.get("HMC_PLOT_OUT", os.path.join(BASE, "figures/output"))
os.makedirs(OUTDIR, exist_ok=True)

try:
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
except NameError:  # interactive cell run
    sys.path.insert(0, os.path.join(BASE, "plots"))
from style import (set_style, manhattan_plot, peak_label, label_track, thin_tick_labels,
                   PRIMARY, NEUTRAL, THRESHOLD, CHR_COLORS)
set_style()

GWAS = "ADRD2026_all"
CAP = 18

# %%
# ---- data ----
R = os.path.join(BASE, "04SummStats/07_results/results")
allres = pd.read_csv(os.path.join(R, "all_twas_results.tsv"), sep="\t")
allres = allres[allres["gwas"] == GWAS].copy()
allres["nlogp"] = -np.log10(allres["p_omni"].clip(lower=1e-300))
allres["capped"] = allres["nlogp"] > CAP
allres["nlogp_plot"] = allres["nlogp"].clip(upper=CAP)
lam = pd.read_csv(os.path.join(R, "lambda_gc_summary.tsv"), sep="\t").query("gwas == @GWAS")
lam = lam.set_index("panel")["lambda_gc"]

res = allres[allres["panel"] == "1kg_eur"].sort_values(["chr_num", "peak_start"]).copy()
res["chr_str"] = "chr" + res["chr_num"].astype(int).astype(str)
res["pos"] = (res["peak_start"] + res["peak_end"]) / 2
res["pval_plot"] = 10 ** (-res["nlogp_plot"])
n = len(res)
print(f"1kg_eur panel: n = {n}, lambda_GC = {lam['1kg_eur']:.3f}, "
      f"FDR = {(res['fdr'] < 0.05).sum()}, Bonf = {(res['bonferroni'] < 0.05).sum()}")

# %%
########################################################################
#   Figure S4a: Manhattan (1000G EUR panel; chromosome greys)
########################################################################
fig, ax = plt.subplots(figsize=(7, 3))
manhattan_plot(res, genome="hg38", chrom_col="chr_str", pos_col="pos",
               pval_col="pval_plot", ax=ax, s=8, alpha=.6, rasterized=True)
ax.axhline(-np.log10(0.05 / n), ls="--", color=THRESHOLD, lw=.8)
ax.set_ylim(0, CAP * 1.1)
ax.set_xlabel("Chromosome"); ax.set_ylabel("−log₁₀ ACAT-O p")
ax.set_title(f"5WAS of AD, 1000G EUR LD panel (λ_GC = {lam['1kg_eur']:.2f}); "
             f"p < 10⁻¹⁶ capped at {CAP}")
fig.savefig(os.path.join(OUTDIR, "S4a_5was_manhattan_1kg.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S4a_5was_manhattan_1kg.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S4a ended ----------------------------

# %%
########################################################################
#   Figure S4b: QQ (1000G EUR panel)
########################################################################
q = res.sort_values("nlogp", ascending=False).reset_index(drop=True)
q["exp"] = -np.log10((np.arange(1, n + 1) - 0.5) / n)
fig, ax = plt.subplots(figsize=(3, 3))
ax.scatter(q.loc[~q["capped"], "exp"], q.loc[~q["capped"], "nlogp_plot"], s=6,
           color=NEUTRAL, linewidth=0, rasterized=True)
ax.scatter(q.loc[q["capped"], "exp"], q.loc[q["capped"], "nlogp_plot"], s=18,
           color=NEUTRAL, marker="^", linewidth=0)
ax.axline((0, 0), slope=1, ls="--", color="grey", lw=.8)
ax.set_xlabel("Expected −log₁₀ p"); ax.set_ylabel("Observed −log₁₀ p")
ax.set_ylim(0, CAP * 1.05)
ax.text(0.05, 0.95, f"λ_GC = {lam['1kg_eur']:.2f}\n{(res['fdr'] < 0.05).sum()} FDR < 0.05\n"
        f"{(res['bonferroni'] < 0.05).sum()} Bonferroni", transform=ax.transAxes,
        ha="left", va="top", fontsize=8)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "S4b_5was_qq_1kg.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S4b_5was_qq_1kg.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S4b ended ----------------------------

# %%
########################################################################
#   Figure S4c: mirror plot — ROSMAP panel (up) vs 1000G (down)
#   red = FDR < 0.05 in both panels (YL: compare the two panels)
########################################################################
anno = pd.read_csv(os.path.join(BASE, "data/ROSMAP/hmc_gene_annotation.txt"), sep="\t")
gmap = anno.drop_duplicates("peak_id").set_index("peak_id")["gene_name"]
rz = allres[allres["panel"] == "rosmap"].set_index("peak_id")
kz = allres[allres["panel"] == "1kg_eur"].set_index("peak_id")

base = rz[["chr_num", "peak_start"]].sort_values(["chr_num", "peak_start"])
offset = base.groupby("chr_num")["peak_start"].max().cumsum().shift(fill_value=0)
xpos = base["peak_start"] + base["chr_num"].map(offset)
ticks = xpos.groupby(base["chr_num"]).median()

sig_r = set(rz.index[rz["fdr"] < 0.05]); sig_k = set(kz.index[kz["fdr"] < 0.05])
both = sig_r & sig_k

fig, ax = plt.subplots(figsize=(7, 3.6))
for i, (c, d) in enumerate(base.groupby("chr_num")):
    pk = d.index; kk = [p for p in pk if p in kz.index]
    col = CHR_COLORS[i % 2]
    ax.scatter(xpos[pk], rz.loc[pk, "nlogp_plot"], s=6, color=col, linewidth=0,
               rasterized=True)
    ax.scatter(xpos[kk], -kz.loc[kk, "nlogp_plot"], s=6, color=col, linewidth=0,
               rasterized=True)
for tab, sgn in [(rz, 1), (kz, -1)]:
    bb = [p for p in both if p in xpos.index and p in tab.index]
    cap = tab.loc[bb, "capped"].values
    yy = sgn * tab.loc[bb, "nlogp_plot"].values; xx = xpos[bb].values
    ax.scatter(xx[~cap], yy[~cap], s=16, color="red", zorder=5, linewidth=0)
    ax.scatter(xx[cap], yy[cap], s=26, color="red", zorder=5, linewidth=0,
               marker="^" if sgn > 0 else "v")
ax.axhline(-np.log10(0.05 / len(rz)), ls="--", color=THRESHOLD, lw=.7)
ax.axhline(np.log10(0.05 / len(kz)), ls="--", color=THRESHOLD, lw=.7)
ax.axhline(0, color="0.3", lw=.8)
ax.set_xlim(xpos.min() - 3e7, xpos.max() + 3e7)
ax.set_ylim(-CAP * 1.1, CAP * 1.5)
CANON = [("TMEM106B", 7, 12.23e6), ("MS4A6E", 11, 60.33e6), ("PICALM", 11, 86.04e6),
         ("ADAM10", 15, 58.62e6), ("APOE", 19, 44.95e6)]
lx, ly, ll = [], [], []
for name, c, p0 in CANON:
    cand = [p for p in both if p in xpos.index and rz.loc[p, "chr_num"] == c
            and abs(rz.loc[p, "peak_start"] - p0) < 0.6e6]
    if cand:
        p = max(cand, key=lambda q: rz.loc[q, "nlogp"])
        lx.append(xpos[p]); ly.append(rz.loc[p, "nlogp_plot"]); ll.append(name)
label_track(ax, lx, ly, ll, y_text=CAP * 1.15, min_gap_frac=0.085, fontsize=7)
yt = [-15, -10, -5, 0, 5, 10, 15]
ax.set_yticks(yt); ax.set_yticklabels([str(abs(v)) for v in yt])
thin_tick_labels(ax, ticks.values, ticks.index, fontsize=8)  # skip colliding chr labels
ax.set_xlabel("Chromosome")
ax.set_ylabel("1000G  ↓    −log₁₀ p    ↑  ROSMAP")
ax.set_title(f"ROSMAP vs 1000G LD panel: {len(both)} peaks FDR < 0.05 in both "
             f"({len(sig_r)} ROSMAP, {len(sig_k)} 1000G)", fontsize=9)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "S4c_5was_mirror.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S4c_5was_mirror.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S4c ended ----------------------------
