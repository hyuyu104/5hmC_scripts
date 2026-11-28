# %%
# Figure S1 — EN model size + genomic annotation of predictable peaks
#   S1a  EN model size (nonzero SNP coefficients per predictable peak)
#   S1b  gene feature + CpG-island context (% of peaks, predictable vs non-predictable)
#   S1c  brain DLPFC (Roadmap E073) ChromHMM state enrichment (adjusted OR forest)
#   S1d  peak properties (width, CpG density, GC, 5hmC mean/SD, #cis-SNPs) + joint OR/SD
# Annotation results come from 01ENModel/05_peak_annotation (run that first).
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

BASE = os.environ.get("HMC_BASE", "<PROJECT_DIR>")
OUTDIR = os.environ.get("HMC_PLOT_OUT", os.path.join(BASE, "figures/output"))
os.makedirs(OUTDIR, exist_ok=True)

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, PRIMARY, NEUTRAL, THRESHOLD
set_style()

ANNO = os.path.join(BASE, "01ENModel/05_peak_annotation/results")
SET_COLORS = {"Non-predictable": NEUTRAL, "Predictable": PRIMARY}


def save(fig, name):
    fig.savefig(os.path.join(OUTDIR, name + ".svg"), bbox_inches="tight", transparent=True)
    fig.savefig(os.path.join(OUTDIR, name + ".png"), dpi=300, bbox_inches="tight")


# %%
# ---- data ----
peaks = pd.read_csv(
    os.path.join(BASE, "01ENModel/02b_EN_ROSMAP/results/summary/all_peaks_cv_r2.tsv"),
    sep="\t")
peaks["selected"] = peaks["mean_cv_R2"] > 0.1
sel = peaks[peaks["selected"]]
print("nonzero-coef (selected): median = %d  range = %d-%d"
      % (sel["n_nonzero_coef"].median(),
         sel["n_nonzero_coef"].min(), sel["n_nonzero_coef"].max()))

enr = pd.read_csv(os.path.join(ANNO, "enrichment.tsv"), sep="\t")
joint = pd.read_csv(os.path.join(ANNO, "property_joint_model.tsv"), sep="\t").set_index("covariate")
pa = pd.read_csv(os.path.join(ANNO, "peak_annotation.tsv"), sep="\t",
                 usecols=["peak_id", "tested", "predictable", "width", "gc", "cpg_density",
                          "hmc_mean", "hmc_sd", "n_cis_snp"])
pa = pa[pa["tested"]].copy()
pa["set"] = np.where(pa["predictable"], "Predictable", "Non-predictable")
assert pa["predictable"].sum() == len(sel) == 2059

# %%
########################################################################
#   Figure S1a: distribution of EN model size (nonzero SNP coefficients)
########################################################################
fig, ax = plt.subplots(figsize=(3.2, 3))
ax.hist(sel["n_nonzero_coef"], bins=40, color=PRIMARY, alpha=.7)
ax.set_xlabel("Nonzero SNP coefficients per peak")
ax.set_ylabel("Number of peaks")
ax.set_title(f"EN model size (n = {len(sel)} peaks)")
save(fig, "S1a_model_size")
# ------------------------ Figure S1a ended ----------------------------

# %%
########################################################################
#   Figure S1b: gene feature + CpG-island context (peak midpoint)
#   * = FDR < 0.05 for the fully adjusted logistic OR
########################################################################
GF = ["Promoter", "5'UTR", "3'UTR", "Exon", "Intron", "Downstream", "Distal intergenic"]
CG = ["Island", "Shore", "Shelf", "Open sea"]
fig, axes = plt.subplots(1, 2, figsize=(7, 3), sharey=True,
                         gridspec_kw={"width_ratios": [len(GF), len(CG)]})
for ax, fam, levels, title in [(axes[0], "gene_feature", GF, "Gene feature"),
                               (axes[1], "cgi_context", CG, "CpG-island context")]:
    e = enr[enr["family"] == fam].set_index("level").reindex(levels)
    x = np.arange(len(levels)); w = 0.38
    ax.bar(x - w / 2, e["pct_nonpred"], w, color=NEUTRAL, label="Non-predictable")
    ax.bar(x + w / 2, e["pct_pred"], w, color=PRIMARY, label="Predictable")
    for xi, (p, f) in enumerate(zip(e["pct_pred"], e["fdr_adj_full"])):
        if pd.notna(f) and f < 0.05:
            ax.text(xi + w / 2, p + 1, "*", ha="center", va="bottom", fontsize=11)
    ax.set_xticks(x); ax.set_xticklabels(levels, rotation=35, ha="right")
    ax.set_title(title)
    ax.spines[["top", "right"]].set_visible(False)
axes[0].set_ylabel("% of peaks")
axes[0].set_ylim(0, 105)
axes[0].legend(loc="upper left")
save(fig, "S1b_gene_feature_cgi")
# ------------------------ Figure S1b ended ----------------------------

# %%
########################################################################
#   Figure S1c: brain DLPFC (E073) ChromHMM — adjusted OR, predictable vs non
#   States with < 5 predictable peaks are not tested (listed in the caption).
########################################################################
STATE_NAMES = {
    "1_TssA": "Active TSS", "2_TssAFlnk": "Flanking active TSS", "3_TxFlnk": "Transcr. at 5'/3'",
    "4_Tx": "Strong transcription", "5_TxWk": "Weak transcription",
    "6_EnhG": "Genic enhancer", "7_Enh": "Enhancer", "8_ZNF/Rpts": "ZNF genes & repeats",
    "9_Het": "Heterochromatin", "10_TssBiv": "Bivalent TSS", "11_BivFlnk": "Flanking bivalent",
    "12_EnhBiv": "Bivalent enhancer", "13_ReprPC": "Repressed Polycomb",
    "14_ReprPCWk": "Weak repressed Polycomb", "15_Quies": "Quiescent/low"}
ORDER = list(STATE_NAMES)
c = enr[(enr["family"] == "E073_state") & enr["OR_adj_full"].notna()
        & (enr["level"] != "Unannotated")].copy()
c["rank"] = c["level"].map(ORDER.index)
c = c.sort_values("rank", ascending=False).reset_index(drop=True)
fig, ax = plt.subplots(figsize=(4.6, 2.8))
y = np.arange(len(c))
sig = c["fdr_adj_full"] < 0.05
ax.axvline(1, color=THRESHOLD, ls="--", lw=.8)
ax.errorbar(c["OR_adj_full"], y,
            xerr=[c["OR_adj_full"] - c["lo_adj_full"], c["hi_adj_full"] - c["OR_adj_full"]],
            fmt="none", ecolor="0.4", elinewidth=1, capsize=2)
ax.scatter(c["OR_adj_full"], y, c=np.where(sig, PRIMARY, NEUTRAL), s=28, zorder=3)
ax.set_xscale("log")
ax.set_xticks([0.2, 0.5, 1, 2]); ax.set_xticklabels(["0.2", "0.5", "1", "2"])
ax.set_yticks(y)
ax.set_yticklabels([f"{STATE_NAMES[s]} ({n:,})" for s, n in zip(c["level"], c["n_pred"])])
ax.set_xlabel("Adjusted OR (predictable vs non-predictable)")
ax.set_title("Brain DLPFC chromatin state (Roadmap E073)")
ax.spines[["top", "right"]].set_visible(False)
save(fig, "S1c_chromhmm_brain")
print("S1c untested states (<5 predictable peaks):",
      enr[(enr["family"] == "E073_state") & enr["OR_adj_full"].isna()][["level", "n_pred"]]
      .to_string(index=False))
# ------------------------ Figure S1c ended ----------------------------

# %%
########################################################################
#   Figure S1d: peak properties; OR per SD from the joint logistic model
########################################################################
props = [("width", "Peak width (log10 bp)", True, "log10_width"),
         ("cpg_density", "CpGs per 100 bp", False, "cpg_density"),
         ("gc", "GC fraction", False, "gc"),
         ("hmc_mean", "Mean 5hmC", False, "hmc_mean"),
         ("hmc_sd", "SD of 5hmC", False, "hmc_sd"),
         ("n_cis_snp", "cis-SNPs ±1 Mb (log10)", True, "log10_ncis")]
fig, axes = plt.subplots(1, len(props), figsize=(10, 2.8))
order = ["Non-predictable", "Predictable"]
for ax, (col, lab, logy, jkey) in zip(axes, props):
    d = pa[["set", col]].copy()
    if logy:
        d[col] = np.log10(d[col])
    sns.violinplot(d, x="set", y=col, hue="set", order=order, palette=SET_COLORS,
                   cut=0, inner="box", density_norm="width", linewidth=.6, legend=False, ax=ax)
    # clip extreme tails so the bulk is visible
    lo, hi = d[col].quantile([0.001, 0.999])
    ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
    r = joint.loc[jkey]
    ax.set_title(f"{lab}\nOR/SD = {r['OR_per_SD']:.2f}", fontsize=9)
    ax.set_xlabel(None); ax.set_ylabel(None)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Non-pred.", "Pred."])
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
save(fig, "S1d_peak_properties")
# ------------------------ Figure S1d ended ----------------------------

# Remove the superseded host-gene placeholder panel (old S1b)
for ext in ("svg", "png"):
    f = os.path.join(OUTDIR, f"S1b_annotation.{ext}")
    if os.path.exists(f):
        os.remove(f)
