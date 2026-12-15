# %%
# Figure S8 (NEW, Nov 2026) — UK Biobank trait panel (03UKB/04_multi_trait)
#   A: QQ of predicted-5hmC association p for each trait incl. the permuted-phenotype null
#   B: own-trait GWAS-Catalog enrichment: % of significant peaks within 100 kb of a
#      trait-associated SNP (observed) vs 10,000 random draws of tested peaks (null 95% range)
#      Bonferroni set for quantitative traits; FDR set for AD-by-proxy (1 Bonferroni peak)
#   (Dec 2026: reads the ~446k REGENIE run, 03UKB/05_ukb400k; override with HMC_UKB_MT)
#   C: cross-trait specificity: fold enrichment of each trait's FDR peaks (rows) near each
#      trait's GWAS-Catalog loci (columns); own trait outlined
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
from style import set_style, PRIMARY, NEUTRAL, THRESHOLD
set_style()

MT = os.environ.get("HMC_UKB_MT", os.path.join(BASE, "03UKB/05_ukb400k"))  # Dec 2026 ~446k REGENIE run
traits = pd.read_csv(os.path.join(MT, "traits.tsv"), sep="\t")
LAB = dict(zip(traits["trait"], traits["label"]))
LAB.update({"reaction_time": "Reaction time", "ad_proxy": "AD-by-proxy",
            "dementia": "Dementia", "null_perm": "Permuted null", "ldl": "LDL-C",
            "crp": "CRP"})
ORDER = ["bmi", "height", "ldl", "hba1c", "crp", "reaction_time", "ad_proxy",
         "dementia", "null_perm"]
COL = dict(zip(ORDER, list(plt.get_cmap("tab10").colors[:8]) + ["black"]))
CAP = 30

# %%
# ---- data ----
a = pd.read_csv(os.path.join(MT, "results/assoc_all_traits.tsv"), sep="\t")
enr = pd.read_csv(os.path.join(MT, "results/enrichment/enrichment_summary.tsv"), sep="\t")
mat = pd.read_csv(os.path.join(MT, "results/enrichment/cross_trait_matrix.tsv"), sep="\t")
summ = pd.read_csv(os.path.join(MT, "results/summary_traits.tsv"), sep="\t").set_index("trait")
print(summ[["n_analysed", "lambda_gc", "n_fdr05", "n_bonf05"]])

# %%
########################################################################
#   Figure S8a: QQ per trait (overlay), -log10 p capped at CAP
########################################################################
fig, ax = plt.subplots(figsize=(3.4, 3.4))
for t in ORDER:
    d = a[a["trait"] == t]
    obs = np.sort(-np.log10(d["p_meta"].clip(lower=1e-300).values))[::-1]
    exp = -np.log10((np.arange(1, len(obs) + 1) - 0.5) / len(obs))
    lw = 1.6 if t == "null_perm" else 1.0
    ax.plot(exp, np.minimum(obs, CAP), color=COL[t], lw=lw,
            ls="--" if t == "null_perm" else "-",
            label=f"{LAB[t]} (λ={summ.loc[t, 'lambda_gc']:.2f})")
ax.axline((0, 0), slope=1, color="grey", lw=.7, ls=":")
ax.set_ylim(0, CAP * 1.03)
ax.set_xlabel("Expected −log₁₀ p"); ax.set_ylabel(f"Observed −log₁₀ p (capped at {CAP})")
ax.legend(fontsize=6.5, loc="upper left", handlelength=1.5)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "S8a_ukb_traits_qq.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S8a_ukb_traits_qq.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S8a ended ----------------------------

# %%
########################################################################
#   Figure S8b: own-trait GWAS-locus enrichment (observed vs permutation null)
########################################################################
rows = []
for t in ["bmi", "height", "ldl", "hba1c", "crp", "reaction_time", "ad_proxy"]:
    # Bonferroni set when it has >= 3 peaks (enrichment computed), else the FDR set
    eb = enr[(enr["trait"] == t) & (enr["set"] == "Bonferroni")]
    st = "Bonferroni" if len(eb) and pd.notna(eb["fold"].iloc[0]) else "FDR"
    r = enr[(enr["trait"] == t) & (enr["set"] == st)]
    if not len(r) or pd.isna(r["fold"].iloc[0]):
        continue
    r = r.iloc[0]
    rows.append(dict(trait=t, set=st, n=int(r["n_sig"]), obs=r["pct_100kb_obs"],
                     null=r["pct_100kb_null"], lo=r["null_lo"], hi=r["null_hi"],
                     fold=r["fold"], p=r["p_perm"]))
e = pd.DataFrame(rows)[::-1].reset_index(drop=True)
fig, ax = plt.subplots(figsize=(3.6, 2.9))
y = np.arange(len(e))
ax.hlines(y, e["lo"], e["hi"], color=NEUTRAL, lw=4, label="Null 95% range")
ax.scatter(e["null"], y, color="0.45", s=12, zorder=3, label="Null mean")
ax.scatter(e["obs"], y, color=PRIMARY, s=30, zorder=4, label="Observed", clip_on=False)
for yi, r in e.iterrows():
    ax.text(106, yi, f"{r['fold']:.1f}×", va="center", ha="left", fontsize=7)
ax.text(106, len(e) - 0.3, "fold", va="bottom", ha="left", fontsize=7, style="italic")
ax.set_yticks(y)
ax.set_yticklabels([f"{LAB[t]} (n={n}{', FDR' if s == 'FDR' else ''})"
                    for t, n, s in zip(e["trait"], e["n"], e["set"])], fontsize=7.5)
ax.set_xlim(0, 100)
ax.set_xlabel("% significant peaks within 100 kb\nof an own-trait GWAS Catalog SNP")
ax.legend(fontsize=6.5, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3,
          handletextpad=0.3, columnspacing=1.0)
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(OUTDIR, "S8b_ukb_own_trait_enrichment.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S8b_ukb_own_trait_enrichment.png"), dpi=300,
            bbox_inches="tight")
# ------------------------ Figure S8b ended ----------------------------

# %%
########################################################################
#   Figure S8c: cross-trait specificity matrix (FDR peak sets x GWAS-Catalog sets)
########################################################################
TR = [t for t in ["bmi", "height", "ldl", "hba1c", "crp", "reaction_time", "ad_proxy"]
      if t in set(mat["trait"])]
gid = dict(zip(traits["trait"], traits["gwas_id"]))
M = mat.pivot(index="trait", columns="gwas_id", values="fold").loc[TR, [gid[t] for t in TR]]
P = mat.pivot(index="trait", columns="gwas_id", values="p_perm").loc[TR, [gid[t] for t in TR]]
nsig = mat.drop_duplicates("trait").set_index("trait")["n_sig"]
fig, ax = plt.subplots(figsize=(3.9, 3.3))
im = ax.imshow(np.log2(M.clip(lower=0.25).values), cmap="Blues", vmin=0, vmax=4.5)
for i in range(len(TR)):
    for j in range(len(TR)):
        v = M.values[i, j]; pp = P.values[i, j]
        ax.text(j, i, f"{v:.1f}" + ("*" if pp < 0.05 else ""), ha="center", va="center",
                fontsize=6.5, color="white" if np.log2(max(v, .25)) > 2.6 else "black")
    ax.add_patch(plt.Rectangle((i - .5, i - .5), 1, 1, fill=False, ec=THRESHOLD, lw=1.4))
ax.set_xticks(range(len(TR))); ax.set_xticklabels([LAB[t] for t in TR], rotation=40,
                                                   ha="right", fontsize=7)
ax.set_yticks(range(len(TR)))
ax.set_yticklabels([f"{LAB[t]} (n={int(nsig[t])})" for t in TR], fontsize=7)
ax.set_xlabel("GWAS Catalog loci of trait"); ax.set_ylabel("FDR-significant peaks of trait")
cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
cb.set_label("log₂ fold enrichment\n(within 100 kb)", fontsize=7); cb.ax.tick_params(labelsize=7)
ax.set_title("Cross-trait specificity (* p_perm < 0.05; red = own trait)", fontsize=8)
fig.savefig(os.path.join(OUTDIR, "S8c_ukb_cross_trait.svg"), bbox_inches="tight",
            transparent=True)
fig.savefig(os.path.join(OUTDIR, "S8c_ukb_cross_trait.png"), dpi=300, bbox_inches="tight")
# ------------------------ Figure S8c ended ----------------------------
