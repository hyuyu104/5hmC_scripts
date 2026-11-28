# %%
# Figure S7 — global 5hmC comparison between AD cases and controls (secondary)
#   observed vs predicted, unadjusted vs covariate-adjusted, per metric
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

BASE = "<PROJECT_DIR>"
OUTDIR = os.path.join(BASE, "figures/output")
os.makedirs(OUTDIR, exist_ok=True)

sys.path.insert(0, os.path.join(BASE, "plots"))
from style import set_style, PRIMARY, ACCENT, NEUTRAL
set_style()

# %%
# ---- data ----
# comparison_results.tsv: test_id,data,phenotype,peakset,metric,model(adjusted?),
#                         beta_meta,se_meta,z_meta,p_meta,n_strata,n_total,...
comp = pd.read_csv(
    os.path.join(BASE, "05Supplementary/01_global_5hmC/results/comparison_results.tsv"), sep="\t")
# focus on the AD case/control contrast
comp = comp[comp["phenotype"] == "ad_nia_aa"].copy()
# test_id 1_* = observed 5hmC, 2_* = predicted; peakset full = all peaks, modeled = 2,059
SRC = {"1_rosmap_obs": "Observed", "2_rosmap_pred": "Predicted"}
PS = {"full": "all peaks", "modeled": "modeled peaks"}
comp["group"] = comp["test_id"].map(SRC).fillna(comp["test_id"]) + ", " + \
    comp["peakset"].map(PS).fillna(comp["peakset"])
MLAB = {"mean": "Mean 5hmC", "meanz": "Mean z-scored 5hmC", "median": "Median 5hmC"}
print(comp[["group", "metric", "model", "beta_meta", "p_meta"]].to_string(index=False))

# %%
########################################################################
#   Figure S7: forest of global 5hmC case-control effect, faceted by
#              metric; unadjusted vs adjusted side by side
########################################################################
metrics = sorted(comp["metric"].unique())
fig, axes = plt.subplots(1, len(metrics), figsize=(2.8 * len(metrics), 3), sharey=True)
for ax, met in zip(np.atleast_1d(axes), metrics):
    d = comp[comp["metric"] == met]
    for model, sub, dy, col in [
            ("unadjusted", d[d["model"] == "unadjusted"], -0.15, PRIMARY),
            ("adjusted", d[d["model"] == "adjusted"], 0.15, ACCENT)]:
        y = np.arange(len(sub)) + dy
        # x 1000 so tick labels stay short (-0.005 / 0.000 ran together)
        ax.errorbar(sub["beta_meta"] * 1e3, y, xerr=1.96 * sub["se_meta"] * 1e3,
                    fmt="o", capsize=2, label=model, color=col)
        ax.set_yticks(np.arange(len(sub))); ax.set_yticklabels(sub["group"])
    ax.axvline(0, ls="--", lw=.8, color=NEUTRAL)
    ax.set_title(MLAB.get(met, met))
    ax.locator_params(axis="x", nbins=4)
# legend outside the last facet (inside it covered the median-panel CIs)
np.atleast_1d(axes)[-1].legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8)
fig.supxlabel("Case−control effect (β × 10³)", fontsize=10)  # one shared label (3 collided)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "S7_global_5hmc.svg"),
            bbox_inches="tight", transparent=True)
# ------------------------ Figure S7 ended -----------------------------
