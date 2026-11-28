# %%
# Shared figure style for the 5hmC manuscript plots.
# Color code and manhattan_plot() distilled from figures/test.ipynb so that the
# main and supplementary figures share one consistent look.
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap

# ---- color code (from figures/test.ipynb) --------------------------------
PRIMARY = "darkblue"                          # emphasis: selected / significant peaks,
                                              #           histograms, top hits, forests
NEUTRAL = "0.7"                               # neutral grey points (QQ, background scatter)
THRESHOLD = "red"                             # significance / reference thresholds (dashed)
ACCENT = sns.color_palette("pastel")[-4]      # secondary accent (lollipops, 2nd series)
CHR_COLORS = sns.color_palette("tab20")[-2:]  # alternating chromosome greys for manhattans

# truncated grey_r colormap for 2D density (grey_r restricted to 0.2-0.7)
_grey = sns.color_palette("gray_r", as_cmap=True)  # "grey_r" alias missing in older mpl
DENSITY_CMAP = LinearSegmentedColormap.from_list(
    "grey_truncated", _grey(np.linspace(0.2, 0.7, 256)))


def set_style():
    """Apply the shared rcParams used across all figures."""
    plt.rcParams["legend.frameon"] = False
    plt.rcParams["font.size"] = 10
    plt.rcParams["legend.fontsize"] = 10
    plt.rcParams["legend.title_fontsize"] = 10
    plt.rcParams["axes.titlesize"] = 10
    plt.rcParams["axes.labelsize"] = 10
    plt.rcParams["xtick.labelsize"] = 10
    plt.rcParams["ytick.labelsize"] = 10
    _patch_tight_savefig()


# matplotlib 3.8 bug: with bbox_inches="tight", an axis label (or title) that is wider/
# taller than its axes is NOT fully counted, so it gets clipped at the figure edge
# (e.g. Fig 2D x-label, Fig S2 y-label). Patch Figure.savefig once so that every
# tight save also counts all axis labels / titles / suptitle.
def _label_artists(fig):
    arts = list(fig.get_default_bbox_extra_artists())
    for ax in fig.axes:
        arts += [ax.xaxis.label, ax.yaxis.label, ax.title, ax._left_title,
                 ax._right_title]
    if getattr(fig, "_suptitle", None) is not None:
        arts.append(fig._suptitle)
    return [a for a in arts if a.get_visible()]


def _patch_tight_savefig():
    from matplotlib.figure import Figure
    if getattr(Figure.savefig, "_hmc_patched", False):
        return
    _orig = Figure.savefig

    def savefig(self, *args, **kwargs):
        if kwargs.get("bbox_inches") == "tight" and kwargs.get("bbox_extra_artists") is None:
            self.canvas.draw()  # place labels before measuring
            kwargs["bbox_extra_artists"] = _label_artists(self)
        return _orig(self, *args, **kwargs)

    savefig._hmc_patched = True
    Figure.savefig = savefig


def thin_tick_labels(ax, xs, labels, fontsize=9, pad_pt=1.5):
    """Set x ticks at xs but blank any label that would collide with the previously
    kept one (chromosome labels 15-22 on narrow Manhattans). Tick marks are kept."""
    fig = ax.figure
    xs = np.asarray(xs, float)
    labels = [str(l) for l in labels]
    ax.set_xticks(xs)
    x0, x1 = ax.get_xlim()
    w_pt = ax.get_position().width * fig.get_figwidth() * 72
    per_pt = (x1 - x0) / w_pt                     # data units per point
    keep, last_right = [], -np.inf
    for x, l in zip(xs, labels):
        half = 0.5 * len(l) * 0.64 * fontsize * per_pt  # DejaVu digit = 0.636 em
        if x - half >= last_right + pad_pt * per_pt:
            keep.append(l); last_right = x + half
        else:
            keep.append("")
    ax.set_xticklabels(keep, rotation=0, fontsize=fontsize)


def manhattan_plot(
    df, ax, chrom_col="chr", pos_col="pos", pval_col="pval",
    genome="mm10", alpha=.5, s=10, colors=None, set_ticks=True, **kwargs
):
    """Manhattan scatter (adapted from figures/test.ipynb).

    df[chrom_col] must be strings like 'chr1'..'chr22'; autosomes only.
    y is -log10(df[pval_col]); chromosomes are laid out by UCSC chrom.sizes.

    The layout always uses all autosomes (chr1-22), so a second call with a subset of
    peaks (e.g. highlighted hits) lands on the same x positions as the full-data call.
    Before 2026-11-10 the layout used only the chromosomes present in df, which shifted
    a highlight layer whenever it lacked a chromosome (Fig 5A: no BMI hits on 14/19/21).
    Pass set_ticks=False for overlay calls so they keep the base call's tick labels.
    """
    if not df[chrom_col].iloc[0].startswith("chr"):
        raise ValueError("Chromosome name should start with 'chr'")
    df = df.copy()

    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/bigZips/{genome}.chrom.sizes"
    chrom_sizes = pd.read_csv(url, sep="\t", header=None, names=["chrom", "length"])
    chrom_sizes = chrom_sizes[chrom_sizes.chrom.isin([f"chr{i}" for i in range(1, 23)])].copy()

    chrom_sizes["chr.num"] = chrom_sizes["chrom"].str.replace("chr", "").astype(int)
    cum_length = chrom_sizes.sort_values("chr.num")["length"].cumsum()
    chrom_sizes["cum_length"] = cum_length.shift(1).fillna(0)

    df["chr.num"] = df[chrom_col].str.replace("chr", "").astype(int)
    df = pd.merge(df, chrom_sizes, on="chr.num", how="left")
    df["cum_pos"] = df[pos_col] + df["cum_length"]
    df["-log10_pval"] = -np.log10(df[pval_col])

    xticks = df.groupby("chr.num")["cum_pos"].mean()
    total_len = chrom_sizes["length"].sum()
    xlim = (0 - total_len * 0.01, total_len * 1.01)

    ylim = (df["-log10_pval"].min(), df["-log10_pval"].max())
    y_range = np.ptp(ylim)
    ylim = (ylim[0] - y_range * 0.01, ylim[1] + y_range * 0.01)

    if colors is None:
        colors = CHR_COLORS
    palette = {v: colors[(int(v) - 1) % len(colors)] for v in np.unique(df["chr.num"])}
    sns.scatterplot(df, x="cum_pos", y="-log10_pval", s=s, linewidth=0, ax=ax,
                    hue="chr.num", palette=palette, alpha=alpha, legend=False,
                    **kwargs)
    ax.set(xlabel=None, ylabel=None, xlim=xlim, ylim=ylim)
    if set_ticks:
        thin_tick_labels(ax, xticks.values, xticks.index, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)


# ---- shared helpers added 2026-11 (ADRD2026 revision) -------------------
import os as _os
import glob as _glob

# Curated locus labels for the 35 ADRD2026 5WAS hits (ROSMAP panel), matching the
# names used in the manuscript text / Table 1. Peaks not listed fall back to the
# annotation gene name, else "chrN:XX.XX".
AD_LOCUS_LABELS = {
    "C11P029928": "MS4A6E", "C11P031918": "PICALM", "C19P083154": "APOE/APOC",
    "C15P061122": "ADAM10", "C07P161228": "TMEM106B", "C07P161227": "TMEM106B",
    "C10P022536": "TSPAN14", "C14P057804": "SLC24A4", "C10P020650": "IPMK",
    "C15P060449": "SPPL2A", "C16P064578": "chr16:0.45", "C02P089503": "ZNF638",
    "C16P065748": "IQCK", "C16P065749": "IQCK", "C11P029553": "NUP160",
    "C22P108996": "FAM227A", "C21P106291": "chr21:26.65", "C11P029466": "chr11:47.04",
    "C11P029506": "CELF1", "C01P000608": "AADACL3", "C11P034101": "SCARNA11",
    "C20P104941": "chr20:55.89", "C17P071500": "snoU13", "C16P068403": "PDPR",
    "C16P068404": "PDPR", "C05P145072": "chr5:130.92", "C05P148780": "chr5:180.98",
    "C17P069843": "NUP88", "C07P160914": "CCZ1B", "C14P056310": "NT5CP2",
    "C06P150154": "chr6:19.05", "C17P071470": "SSH2", "C07P167366": "ZAN",
    "C02P100882": "GIGYF2", "C14P056311": "HEATR4",
}


def peak_label(peak_id, gene=None, chr_num=None, start=None):
    """Curated label > annotation gene name > chr:Mb > peak_id."""
    if peak_id in AD_LOCUS_LABELS:
        return AD_LOCUS_LABELS[peak_id]
    if isinstance(gene, str) and gene and gene != "nan":
        return gene
    if chr_num is not None and start is not None and not pd.isna(start):
        return f"chr{int(chr_num)}:{start / 1e6:.2f}"
    return str(peak_id)


def label_track(ax, xs, ys, labels, y_text, min_gap_frac=0.035, fontsize=7,
                rotation=0, color="0.15"):
    """Place labels in a horizontal track at height y_text, spread left-to-right
    so they never overlap (min gap = min_gap_frac of the x-range), each joined to
    its point by a thin leader line. Dependency-free (adjustText not in iqtl)."""
    xs = np.asarray(list(xs), float); ys = np.asarray(list(ys), float)
    labels = list(labels)
    if len(xs) == 0:
        return
    o = np.argsort(xs)
    x0, x1 = ax.get_xlim(); gap = (x1 - x0) * min_gap_frac
    tx = xs[o].copy()
    for i in range(1, len(tx)):                      # push right
        tx[i] = max(tx[i], tx[i - 1] + gap)
    over = tx[-1] - (x1 - gap / 2)                   # shift back if off the edge
    if over > 0:
        tx -= over
        for i in range(len(tx) - 2, -1, -1):         # push left
            tx[i] = min(tx[i], tx[i + 1] - gap)
    for k, i in enumerate(o):
        ax.annotate(labels[i], (xs[i], ys[i]), xytext=(tx[k], y_text),
                    textcoords="data", ha="center", va="bottom",
                    fontsize=fontsize, rotation=rotation, color=color,
                    arrowprops=dict(arrowstyle="-", lw=.4, color="0.5",
                                    shrinkA=0, shrinkB=2))


def load_otters_z(base, gwas, model="PRScs", panel="rosmap"):
    """Per-peak FUSION Z of one OTTERS model (direction of the 5WAS association).
    PRS-CS is the model used for direction in Table 1 / Table 2."""
    fs = sorted(_glob.glob(_os.path.join(
        base, f"04SummStats/06_twas/results/{gwas}/{panel}/chr*/{model}.txt")))
    z = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True)
    return (z.rename(columns={"TargetID": "peak_id", "FUSION_Z": "z"})
             .drop_duplicates("peak_id").set_index("peak_id")["z"])
