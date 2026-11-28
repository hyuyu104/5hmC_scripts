# %%
# Figure 3 (manuscript numbering, 261105 draft) — 5hmC-wide association study (5WAS)
#   of Alzheimer's disease. Primary analysis: ADRD2026 consensus GWAS (GCST90704646),
#   ROSMAP in-sample LD panel. (Was Bellenguez2022 before the Nov 2026 revision.)
#   A: Manhattan of ACAT-O p (p < 1e-16 capped; FDR peaks highlighted; loci labelled)
#   B: QQ plot with lambda_GC
#   C: signed PRS-CS Z at the 15 Bonferroni-significant peaks
# Output file names keep the historical "2*" prefix used by the composite.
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
from style import (set_style, manhattan_plot, peak_label, label_track, load_otters_z,
                   PRIMARY, NEUTRAL, THRESHOLD)
set_style()

GWAS, PANEL = "ADRD2026_all", "rosmap"
CAP = 18          # -log10 p display cap; ACAT-O returns p = 0 (< 1e-16) at APOE/PICALM/MS4A6E

# %%
# ---- data ----
R = os.path.join(BASE, "04SummStats/07_results/results")
res = pd.read_csv(os.path.join(R, "all_twas_results.tsv"), sep="\t")
res = res[(res["gwas"] == GWAS) & (res["panel"] == PANEL)].copy()
lam = pd.read_csv(os.path.join(R, "lambda_gc_summary.tsv"), sep="\t")
lam_val = lam[(lam["gwas"] == GWAS) & (lam["panel"] == PANEL)]["lambda_gc"].iloc[0]

anno = pd.read_csv(os.path.join(BASE, "data/ROSMAP/hmc_gene_annotation.txt"), sep="\t")
gmap = anno.drop_duplicates("peak_id").set_index("peak_id")["gene_name"]
res["label"] = [peak_label(p, gmap.get(p), c, s) for p, c, s in
                zip(res["peak_id"], res["chr_num"], res["peak_start"])]
res["z_prscs"] = res["peak_id"].map(load_otters_z(BASE, GWAS, "PRScs", PANEL))

res["nlogp"] = -np.log10(res["p_omni"].clip(lower=1e-300))
res["capped"] = res["nlogp"] > CAP
res["nlogp_plot"] = res["nlogp"].clip(upper=CAP)
res["chr_str"] = "chr" + res["chr_num"].astype(int).astype(str)
res["pos"] = (res["peak_start"] + res["peak_end"]) / 2

n = len(res)
bonf_line = -np.log10(0.05 / n)
fdr_line = -np.log10(res.loc[res["fdr"] < 0.05, "p_omni"].max())
sig = res[res["fdr"] < 0.05]
print(f"{GWAS}/{PANEL}: n = {n}, lambda_GC = {lam_val:.3f}, FDR = {len(sig)}, "
      f"Bonf = {(res['bonferroni'] < 0.05).sum()}, capped = {res['capped'].sum()}")

# %%
########################################################################
#   Figure 3A: Manhattan (chromosome greys; FDR peaks dark blue; loci labelled)
########################################################################
# loci named in the Results text; the strongest FDR peak within the window is labelled
# (kept to 8 so labels stay legible; edit freely when assembling the composite)
LOCI = [("ZNF638", 2, 71.26e6), ("TMEM106B", 7, 12.23e6), ("TSPAN14", 10, 80.39e6),
        ("MS4A6E", 11, 60.33e6), ("PICALM", 11, 86.04e6), ("SLC24A4", 14, 92.42e6),
        ("ADAM10", 15, 58.62e6), ("APOE", 19, 44.95e6)]

d = res.copy(); d["pval_plot"] = 10 ** (-d["nlogp_plot"])
fig, ax = plt.subplots(figsize=(7, 3))
manhattan_plot(d, ax=ax, genome="hg38", chrom_col="chr_str", pos_col="pos",
               pval_col="pval_plot", s=8, alpha=.6, rasterized=True)
# recover cumulative x positions the same way manhattan_plot does
url = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes"
cs = pd.read_csv(url, sep="\t", header=None, names=["chrom", "length"])
cs = cs[cs["chrom"].isin(d["chr_str"].unique())].copy()
cs["chr_num"] = cs["chrom"].str.replace("chr", "").astype(int)
cs = cs.sort_values("chr_num"); cs["off"] = cs["length"].cumsum().shift(1).fillna(0)
d["cum_pos"] = d["pos"] + d["chr_num"].map(cs.set_index("chr_num")["off"])
s = d[d["fdr"] < 0.05]
ax.scatter(s.loc[~s["capped"], "cum_pos"], s.loc[~s["capped"], "nlogp_plot"],
           s=14, color=PRIMARY, zorder=3, linewidth=0)
ax.scatter(s.loc[s["capped"], "cum_pos"], s.loc[s["capped"], "nlogp_plot"],
           s=26, color=PRIMARY, marker="^", zorder=3, linewidth=0)
ax.axhline(bonf_line, ls="--", color=THRESHOLD, lw=.8)
ax.axhline(fdr_line, ls=":", color=THRESHOLD, lw=.8)
ax.set_ylim(0, CAP * 1.45)
lx, ly, ll = [], [], []
for name, c, p0 in LOCI:
    near = s[(s["chr_num"] == c) & ((s["pos"] - p0).abs() < 0.6e6)]
    if near.empty:
        continue
    r = near.loc[near["nlogp"].idxmax()]
    lx.append(r["cum_pos"]); ly.append(r["nlogp_plot"]); ll.append(name)
label_track(ax, lx, ly, ll, y_text=CAP * 1.12, min_gap_frac=0.085, fontsize=7)
ax.set_xlabel("Chromosome"); ax.set_ylabel("−log₁₀ ACAT-O p")
ax.set_title(f"5WAS of AD (ADRD2026 GWAS, ROSMAP LD; λ_GC = {lam_val:.2f})")
ax.legend(handles=[Line2D([], [], ls="--", color=THRESHOLD, lw=.8, label="Bonferroni"),
                   Line2D([], [], ls=":", color=THRESHOLD, lw=.8, label="FDR 5%"),
                   Line2D([], [], ls="", marker="^", color=PRIMARY,
                          label=f"p < 10⁻¹⁶ (capped)")],
          loc="upper left", fontsize=7, ncol=3, bbox_to_anchor=(0, 1.0))
fig.savefig(os.path.join(OUTDIR, "2a_5was_manhattan.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "2a_5was_manhattan.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 3A ended -----------------------------

# %%
########################################################################
#   Figure 3B: QQ plot (capped like 3A; FDR peaks dark blue)
########################################################################
q = res.sort_values("nlogp", ascending=False).reset_index(drop=True)
q["exp"] = -np.log10((np.arange(1, n + 1) - 0.5) / n)
fig, ax = plt.subplots(figsize=(3, 3))
ns = q[q["fdr"] >= 0.05]; sg = q[q["fdr"] < 0.05]
ax.scatter(ns["exp"], ns["nlogp_plot"], s=6, color=NEUTRAL, linewidth=0, rasterized=True)
ax.scatter(sg.loc[~sg["capped"], "exp"], sg.loc[~sg["capped"], "nlogp_plot"], s=10,
           color=PRIMARY, linewidth=0)
ax.scatter(sg.loc[sg["capped"], "exp"], sg.loc[sg["capped"], "nlogp_plot"], s=20,
           color=PRIMARY, marker="^", linewidth=0)
ax.axline((0, 0), slope=1, ls="--", color="grey", lw=.8)
ax.set_xlabel("Expected −log₁₀ p"); ax.set_ylabel("Observed −log₁₀ p")
ax.set_ylim(0, CAP * 1.05)
ax.text(0.05, 0.95, f"λ_GC = {lam_val:.2f}\n{len(sig)} FDR < 0.05\n"
        f"{(res['bonferroni'] < 0.05).sum()} Bonferroni",
        transform=ax.transAxes, ha="left", va="top", fontsize=8)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "2b_5was_qq.svg"), bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "2b_5was_qq.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 3B ended -----------------------------

# %%
########################################################################
#   Figure 3C: signed PRS-CS Z at the Bonferroni-significant peaks
#   (direction of association; sorted by omnibus p)
########################################################################
tt = res[res["bonferroni"] < 0.05].sort_values("p_omni", ascending=False)
ylab = [f"{l} ({p})" for l, p in zip(tt["label"], tt["peak_id"])]
col = np.where(tt["z_prscs"] > 0, "#b2182b", "#2166ac")
fig, ax = plt.subplots(figsize=(3.4, 0.22 * len(tt) + 0.8))
y = np.arange(len(tt))
ax.hlines(y, 0, tt["z_prscs"], color=col, lw=1.2)
ax.scatter(tt["z_prscs"], y, color=col, s=22, zorder=3)
ax.axvline(0, color="0.3", lw=.6)
ax.set_yticks(y); ax.set_yticklabels(ylab, fontsize=8)
ax.set_xlabel("5WAS Z (PRS-CS model)")
ax.set_title(f"Bonferroni-significant peaks (n = {len(tt)})")
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "2c_5was_top_peaks.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "2c_5was_top_peaks.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 3C ended -----------------------------
