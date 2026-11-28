# %%
# Figure 4 (manuscript numbering, 261105 draft; file names keep the "3*" prefix)
#   — individual-level ADSP replication (co-equal biomarker endpoints)
#   A: AD case/control, ADSP-only logistic IVW meta over 14 cohorts with ROSMAP participants
#      removed (02ADSP/06_exclude_rosmap; 0 FDR); the 35 ADRD2026 5WAS hits highlighted,
#      filled = same direction as the 5WAS PRS-CS Z, open = opposite.
#      (Until 2026-11-10 this panel used 02ADSP/05_meta_analysis, which pooled ROSMAP
#      *measured* 5hmC with ADSP predicted 5hmC; ROSMAP carried ~62% of the weight.)
#   B: CSF pTau meta — 3 peaks at FDR<0.05 (co-equal biomarker endpoint)
#   C: pTau 3-peak per-study forest (robustness across 4 ADSP studies)
# AD case/control and total tau give 0 FDR peaks; pTau (a quantitative AD
# endophenotype) yields 3. The pTau peaks are DISTINCT from the 5WAS loci —
# complementary individual-level signal, not replication of the same loci.
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib.pyplot as plt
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
try:
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
except NameError:  # interactive cell run
    sys.path.insert(0, os.path.join(BASE, "plots"))
from style import peak_label, load_otters_z

GWAS = "ADRD2026_all"   # primary 5WAS GWAS (was Bellenguez2022)


def bh_fdr(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    fdr = np.empty(n); fdr[o] = np.minimum.accumulate(
        (p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(fdr, 0, 1)


def repel_labels(ax, xs, ys, labels, min_frac=0.06, fontsize=7):
    """Dependency-free vertical de-overlap of point labels with leader lines."""
    xs = list(xs); ys = list(ys); labels = list(labels)
    ylo, yhi = ax.get_ylim(); gap = (yhi - ylo) * min_frac
    order = sorted(range(len(ys)), key=lambda i: -ys[i])
    newy = list(ys); last = None
    for i in order:
        yy = ys[i]
        if last is not None and last - yy < gap:
            yy = last - gap
        newy[i] = yy; last = yy
    for i in range(len(labels)):
        moved = abs(newy[i] - ys[i]) > 1e-9
        ax.annotate(labels[i], (xs[i], ys[i]), xytext=(xs[i], newy[i]),
                    fontsize=fontsize, ha="left", va="center",
                    arrowprops=dict(arrowstyle="-", lw=.4, color="grey") if moved else None)


anno = pd.read_csv(os.path.join(BASE, "data/ROSMAP/hmc_gene_annotation.txt"),
                   sep="\t")[["peak_id", "peak_chr", "peak_start", "gene_name"]]

# %%
# ================= Panel A: AD case/control meta =================
EXCL = os.path.join(BASE, "02ADSP/06_exclude_rosmap/results")   # ROSMAP participants removed
meta = pd.read_csv(os.path.join(EXCL, "assoc_AD.tsv"), sep="\t").rename(columns={"fdr": "fdr_p"})
meta["nlogp"] = -np.log10(meta["p_meta"].clip(lower=1e-300))
twas = pd.read_csv(
    os.path.join(BASE, "04SummStats/07_results/results/significant_fdr05.tsv"), sep="\t")
hits = twas[(twas["gwas"] == GWAS) & (twas["panel"] == "rosmap")]["peak_id"].unique()
meta = meta.merge(anno, on="peak_id", how="left")
meta["gene_name"] = [peak_label(p, g, str(c).replace("chr", "") if isinstance(c, str) else None, st)
                     for p, g, c, st in zip(meta["peak_id"], meta["gene_name"],
                                            meta["peak_chr"], meta["peak_start"])]
meta["is_5was_hit"] = meta["peak_id"].isin(hits)
meta["z_5was"] = meta["peak_id"].map(load_otters_z(BASE, GWAS, "PRScs", "rosmap"))
meta["concord"] = np.sign(meta["z_5was"]) == np.sign(meta["z_meta"])
h = meta[meta["is_5was_hit"]]
print(f"5WAS hits in meta: {len(h)}; same direction: {h['concord'].sum()}; "
      f"nominal: {(h['p_meta'] < 0.05).sum()}; meta FDR<0.05: {(meta['fdr_p'] < 0.05).sum()}")

########################################################################
#   Figure 3A: ADSP-only AD meta volcano; 5WAS hits highlighted
########################################################################
fig, ax = plt.subplots(figsize=(3.4, 3))
ax.scatter(meta["beta_meta"], meta["nlogp"], s=5, alpha=.3, color="grey")
hc, hd = h[h["concord"]], h[~h["concord"]]
ax.scatter(hc["beta_meta"], hc["nlogp"], s=18, color="red", zorder=3,
           label=f"5WAS hit, same direction ({len(hc)})")
ax.scatter(hd["beta_meta"], hd["nlogp"], s=18, facecolor="white", edgecolor="red",
           lw=1, zorder=3, label=f"5WAS hit, opposite ({len(hd)})")
ax.axhline(-np.log10(0.05), ls="--", lw=.8, color="0.4")
ax.legend(loc="upper left", fontsize=6.5, handletextpad=0.2, borderaxespad=0.2)
# label the strongest peaks (smallest p); 5WAS hits shown in red
lab = meta.sort_values("nlogp", ascending=False).head(6)
repel_labels(ax, lab["beta_meta"], lab["nlogp"], lab["gene_name"], min_frac=0.07)
ax.set_xlabel("Meta log-OR"); ax.set_ylabel("−log₁₀ p")
ax.set_title("Association with binary AD in ADSP")
fig.savefig(os.path.join(OUTDIR, "3a_adsp_ad_volcano.svg"),
            bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "3a_adsp_ad_volcano.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 3A ended -----------------------------

# %%
# ================= Panel B/C: CSF pTau biomarker =================
pt = pd.read_csv(os.path.join(EXCL, "assoc_pTau_RAW.tsv"), sep="\t")   # identical to 03_assoc_one_step
pt["fdr"] = bh_fdr(pt["p_meta"])
pt["bonf"] = (pt["p_meta"] * len(pt)).clip(upper=1)
pt = pt.merge(anno, on="peak_id", how="left")
pt["gene_name"] = [peak_label(p, g, str(c).replace("chr", "") if isinstance(c, str) else None, st)
                   for p, g, c, st in zip(pt["peak_id"], pt["gene_name"],
                                          pt["peak_chr"], pt["peak_start"])]
pt["is_5was_hit"] = pt["peak_id"].isin(hits)
pt["nlogp"] = -np.log10(pt["p_meta"].clip(lower=1e-300))
sig = pt[pt["fdr"] < 0.05].sort_values("p_meta")
print(f"pTau: n={len(pt)}, FDR<0.05 = {len(sig)}")
# supplementary table of pTau FDR peaks
sig[["peak_id", "gene_name", "peak_chr", "peak_start", "beta_meta", "se_meta",
     "z_meta", "p_meta", "fdr", "n_studies", "n_total"]].to_csv(
    os.path.join(OUTDIR, "TableS_ptau_fdr_peaks.tsv"), sep="\t", index=False)

########################################################################
#   Figure 3B: pTau meta volcano; 3 FDR peaks labelled
########################################################################
fig, ax = plt.subplots(figsize=(3.4, 3))
ax.scatter(pt["beta_meta"], pt["nlogp"], s=5, alpha=.3, color="grey")
ax.scatter(sig["beta_meta"], sig["nlogp"], s=20, color="red")
# de-overlap the FDR-peak gene labels (YL: names were on top of each other)
# PDPR and the chr6 peak have near-identical (beta, p), so labels are placed with
# fixed offsets (points), alternating below/above, instead of the vertical repel.
sig_lab = [g + ("*" if w else "") for g, w in zip(sig["gene_name"], sig["is_5was_hit"])]
ax.set_ylim(top=sig["nlogp"].max() * 1.12)
offs = [(-6, -26), (8, -22), (8, 10), (-6, 12)]
for k, (x, y, l) in enumerate(sorted(zip(sig["beta_meta"], sig["nlogp"], sig_lab),
                                     key=lambda t: t[0])):
    dx, dy = offs[k % len(offs)] if x > 0 or k else (-30, -26)
    ax.annotate(l, (x, y), xytext=(dx, dy), textcoords="offset points", fontsize=7,
                ha="left" if dx > 0 else "right", va="center",
                arrowprops=dict(arrowstyle="-", lw=.4, color="grey"))
w = sig[sig["is_5was_hit"]]
ax.scatter(w["beta_meta"], w["nlogp"], s=60, facecolor="none", edgecolor="black",
           lw=.8, zorder=4)
ax.text(0.02, 0.02, "* also a 5WAS hit (ADRD2026)", transform=ax.transAxes,
        fontsize=6.5, ha="left", va="bottom")
ax.axhline(-np.log10(pt[pt["fdr"] < 0.05]["p_meta"].max()), ls="--", lw=.8, color="red")
ax.set_xlabel("Meta effect (β)"); ax.set_ylabel("−log₁₀ p")
ax.set_title("Association with CSF pTau in ADSP")
fig.savefig(os.path.join(OUTDIR, "3b_adsp_ptau_volcano.svg"),
            bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "3b_adsp_ptau_volcano.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 3B ended -----------------------------

# %%
########################################################################
#   Figure 3C: per-study forest of the 3 pTau FDR peaks (4 ADSP studies)
########################################################################
ps = pd.read_csv(
    os.path.join(EXCL, "assoc_pTau_RAW_per_study.tsv"),
    sep="\t")
ps = ps[ps["peak_id"].isin(sig["peak_id"])].merge(
    sig[["peak_id", "gene_name"]], on="peak_id", how="left")
fig, ax = plt.subplots(figsize=(3.8, 3))
peaks = sig["peak_id"].tolist()
studies = sorted(ps["study"].unique())
for j, st in enumerate(studies):
    d = ps[ps["study"] == st].set_index("peak_id").reindex(peaks)
    y = np.arange(len(peaks)) + (j - len(studies) / 2) * 0.15
    ax.errorbar(d["beta"], y, xerr=1.96 * d["se"], fmt="o", ms=4, capsize=2, label=st)
ax.axvline(0, ls="--", lw=.8)
ax.set_yticks(np.arange(len(peaks)))
ax.set_yticklabels([f"{g}{'*' if w else ''} ({p})" for g, w, p in
                    zip(sig["gene_name"], sig["is_5was_hit"], sig["peak_id"])])
ax.set_xlabel("pTau effect (β ± 95% CI)")
ax.set_title("pTau FDR peaks across ADSP studies")
hd_, lb_ = ax.get_legend_handles_labels()
ax.legend(hd_[::-1], lb_[::-1], fontsize=7, loc="upper left", bbox_to_anchor=(1.01, 1.0),
          title="Study", title_fontsize=7)  # legend order = vertical order; outside (overlapped CIs)
fig.savefig(os.path.join(OUTDIR, "3c_ptau_perstudy_forest.svg"),
            bbox_inches="tight", transparent=True)
fig.savefig(os.path.join(OUTDIR, "3c_ptau_perstudy_forest.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure 3C ended -----------------------------
