"""Draft Figure 1A study overview for the 5hmC manuscript.

The diagram follows the manuscript plotting language: dark-blue emphasis,
light-blue structural fills, neutral grey connectors, red significance cues,
and the same sans-serif typography used by the quantitative panels.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import (
    Arc,
    Circle,
    Ellipse,
    FancyArrowPatch,
    FancyBboxPatch,
    PathPatch,
    Polygon,
    Rectangle,
)
from matplotlib.path import Path as MplPath


HERE = Path(__file__).resolve().parent

# Kept in sync with figures/style.py.  Defined locally because this diagram does
# not need seaborn and therefore stays portable across plotting environments.
PRIMARY = "darkblue"
NEUTRAL = "0.7"
THRESHOLD = "red"


OUTDIR = HERE.parent / "output"
OUTDIR.mkdir(parents=True, exist_ok=True)
ASSET_DIR = OUTDIR / "study_overview_assets"

LIGHT_BLUE = "#D7EAF3"
PALE_BLUE = "#EEF6FA"
PALE_GREY = "#F4F4F4"
TEXT_GREY = "#4D4D4D"
ARROW_GREY = "#858585"
CYAN = "#17BECF"
LIGHT_CYAN = "#9EDAE5"
ASPECT = 15.6 / 8.6


def _pt(cx, cy, ux, uy, s):
    """Map local icon coordinates to visually balanced axes coordinates."""
    return cx + ux * s / ASPECT, cy + uy * s


_IMAGE_CACHE = {}


def generated_illustration(name):
    """Return a drawing callback for an image-generated transparent asset."""
    def draw(ax, cx, cy, s):
        path = ASSET_DIR / f"{name}.png"
        if name not in _IMAGE_CACHE:
            _IMAGE_CACHE[name] = mpimg.imread(path)
        image = _IMAGE_CACHE[name]
        ratio = image.shape[1] / image.shape[0]
        height = 1.12 * s
        width = height * ratio / ASPECT
        ax.imshow(
            image,
            extent=(cx - width / 2, cx + width / 2,
                    cy - height / 2, cy + height / 2),
            interpolation="lanczos", aspect="auto", zorder=7,
        )
    return draw


def draw_brain_5hmc(ax, cx, cy, s):
    lobes = [
        (-0.33, 0.18, 0.62, 0.48), (0.02, 0.28, 0.68, 0.52),
        (0.34, 0.10, 0.58, 0.48), (-0.28, -0.15, 0.65, 0.50),
        (0.10, -0.16, 0.72, 0.52),
    ]
    for ux, uy, ww, hh in lobes:
        x, y = _pt(cx, cy, ux, uy, s)
        ax.add_patch(Ellipse(
            (x, y), ww * s / ASPECT, hh * s,
            facecolor=PALE_BLUE, edgecolor=PRIMARY, linewidth=1.1, zorder=6,
        ))
    # Brain stem and cerebellar hint.
    x1, y1 = _pt(cx, cy, 0.18, -0.40, s)
    x2, y2 = _pt(cx, cy, 0.30, -0.75, s)
    ax.plot([x1, x2], [y1, y2], color=PRIMARY, linewidth=1.2, zorder=7)
    for ux, uy in [(-0.32, 0.14), (0.12, 0.24), (0.30, -0.08), (-0.05, -0.18)]:
        x, y = _pt(cx, cy, ux, uy, s)
        ax.plot([x, x], [y - 0.12 * s, y], color=ARROW_GREY,
                linewidth=1.0, zorder=8)
        ax.add_patch(Circle((x, y), 0.065 * s / ASPECT,
                            facecolor=THRESHOLD, edgecolor="white",
                            linewidth=0.5, zorder=9))


def draw_network(ax, cx, cy, s):
    pts = [(-0.55, 0.35), (-0.55, -0.35), (0.0, 0.55), (0.0, 0.0),
           (0.0, -0.55), (0.55, 0.35), (0.55, -0.35)]
    strong = [(0, 2), (0, 3), (1, 3), (3, 5), (4, 6)]
    weak = [(0, 4), (1, 2), (2, 5), (2, 6), (3, 6), (4, 5)]
    for a, b in weak:
        xa, ya = _pt(cx, cy, *pts[a], s)
        xb, yb = _pt(cx, cy, *pts[b], s)
        ax.plot([xa, xb], [ya, yb], color="#C4C4C4", linewidth=0.8, zorder=6)
    for a, b in strong:
        xa, ya = _pt(cx, cy, *pts[a], s)
        xb, yb = _pt(cx, cy, *pts[b], s)
        ax.plot([xa, xb], [ya, yb], color=PRIMARY, linewidth=2.0, zorder=7)
    for i, (ux, uy) in enumerate(pts):
        x, y = _pt(cx, cy, ux, uy, s)
        color = THRESHOLD if i in (0, 5) else (PRIMARY if i in (3, 4) else LIGHT_BLUE)
        ax.add_patch(Circle((x, y), 0.095 * s / ASPECT,
                            facecolor=color, edgecolor=PRIMARY,
                            linewidth=0.8, zorder=8))


def draw_summary_sheet(ax, cx, cy, s):
    # Stacked summary-statistic sheets.
    for ox, oy in [(-0.18, 0.14), (0.0, 0.0)]:
        x, y = _pt(cx, cy, ox - 0.45, oy - 0.55, s)
        ax.add_patch(Rectangle(
            (x, y), 0.9 * s / ASPECT, 1.08 * s,
            facecolor="white", edgecolor=PRIMARY, linewidth=1.0, zorder=6,
        ))
    for j, length in enumerate([0.62, 0.46, 0.72]):
        xa, ya = _pt(cx, cy, -0.28, 0.28 - j * 0.23, s)
        xb, _ = _pt(cx, cy, -0.28 + length, 0.28 - j * 0.23, s)
        ax.plot([xa, xb], [ya, ya], color=ARROW_GREY, linewidth=1.0, zorder=7)
    # Mini coefficient/forest marks.
    for ux, uy in [(-0.15, -0.40), (0.10, -0.22), (0.37, -0.43)]:
        x, y = _pt(cx, cy, ux, uy, s)
        ax.plot([x - 0.11 * s / ASPECT, x + 0.11 * s / ASPECT], [y, y],
                color=PRIMARY, linewidth=1.1, zorder=8)
        ax.add_patch(Circle((x, y), 0.045 * s / ASPECT,
                            facecolor=THRESHOLD, edgecolor="none", zorder=9))


def draw_validation(ax, cx, cy, s):
    x0, y0 = _pt(cx, cy, -0.55, -0.52, s)
    xr, _ = _pt(cx, cy, 0.58, -0.52, s)
    _, yt = _pt(cx, cy, -0.55, 0.56, s)
    ax.plot([x0, xr], [y0, y0], color=TEXT_GREY, linewidth=1.0, zorder=6)
    ax.plot([x0, x0], [y0, yt], color=TEXT_GREY, linewidth=1.0, zorder=6)
    ax.plot([x0, xr], [y0, yt], color=THRESHOLD, linewidth=1.0,
            linestyle=(0, (3, 2)), zorder=6)
    points = [(-0.43, -0.35), (-0.30, -0.18), (-0.22, -0.27), (-0.05, 0.02),
              (0.08, 0.20), (0.18, 0.10), (0.32, 0.37), (0.48, 0.43)]
    for i, (ux, uy) in enumerate(points):
        x, y = _pt(cx, cy, ux, uy, s)
        ax.add_patch(Circle((x, y), 0.045 * s / ASPECT,
                            facecolor=PRIMARY if i > 4 else NEUTRAL,
                            edgecolor="none", zorder=7))


def draw_manhattan(ax, cx, cy, s):
    x0, y0 = _pt(cx, cy, -0.63, -0.50, s)
    xr, _ = _pt(cx, cy, 0.65, -0.50, s)
    _, yt = _pt(cx, cy, -0.63, 0.58, s)
    ax.plot([x0, xr], [y0, y0], color=TEXT_GREY, linewidth=0.9, zorder=6)
    ax.plot([x0, x0], [y0, yt], color=TEXT_GREY, linewidth=0.9, zorder=6)
    ythr = _pt(cx, cy, 0, 0.16, s)[1]
    ax.plot([x0, xr], [ythr, ythr], color=THRESHOLD, linewidth=0.9,
            linestyle=(0, (3, 2)), zorder=6)
    pts = [(-0.56,-0.34),(-0.47,-0.18),(-0.38,-0.29),(-0.29,0.04),
           (-0.20,-0.24),(-0.12,0.43),(-0.03,-0.15),(0.08,-0.31),
           (0.17,-0.06),(0.27,0.23),(0.36,-0.26),(0.46,0.52),(0.57,-0.12)]
    for i, (ux, uy) in enumerate(pts):
        x, y = _pt(cx, cy, ux, uy, s)
        col = PRIMARY if uy > 0.16 else (CYAN if i % 2 else LIGHT_CYAN)
        ax.add_patch(Circle((x, y), 0.045 * s / ASPECT,
                            facecolor=col, edgecolor="none", zorder=7))


def draw_cohort_vial(ax, cx, cy, s):
    people = [(-0.38, 0.10, LIGHT_BLUE), (0.0, 0.25, "#AEBED0"),
              (0.35, 0.06, PALE_GREY)]
    for ux, uy, fill in people:
        x, y = _pt(cx, cy, ux, uy, s)
        ax.add_patch(Circle((x, y + 0.18 * s), 0.13 * s / ASPECT,
                            facecolor=fill, edgecolor=PRIMARY,
                            linewidth=0.9, zorder=8))
        ax.add_patch(Ellipse((x, y - 0.13 * s), 0.48 * s / ASPECT, 0.40 * s,
                             facecolor=fill, edgecolor=PRIMARY,
                             linewidth=0.9, zorder=7))
    vx, vy = _pt(cx, cy, 0.60, -0.48, s)
    ax.add_patch(FancyBboxPatch(
        (vx, vy), 0.23 * s / ASPECT, 0.73 * s,
        boxstyle="round,pad=0.002,rounding_size=0.008",
        facecolor="white", edgecolor=PRIMARY, linewidth=1.0, zorder=9,
    ))
    ax.add_patch(Rectangle((vx, vy), 0.23 * s / ASPECT, 0.27 * s,
                           facecolor=LIGHT_CYAN, edgecolor="none", zorder=9))
    ax.add_patch(Rectangle((vx - 0.015 * s / ASPECT, vy + 0.70 * s),
                           0.26 * s / ASPECT, 0.10 * s,
                           facecolor=PRIMARY, edgecolor=PRIMARY, zorder=10))


def draw_bmi(ax, cx, cy, s):
    # Minimal torso silhouette.
    hx, hy = _pt(cx, cy, 0.0, 0.40, s)
    ax.add_patch(Circle((hx, hy), 0.16 * s / ASPECT,
                        facecolor=PALE_BLUE, edgecolor=PRIMARY,
                        linewidth=1.0, zorder=7))
    verts_local = [(-0.18, 0.20), (-0.42, 0.02), (-0.45, -0.58),
                   (-0.22, -0.63), (0.0, -0.46), (0.22, -0.63),
                   (0.45, -0.58), (0.42, 0.02), (0.18, 0.20), (-0.18, 0.20)]
    verts = [_pt(cx, cy, ux, uy, s) for ux, uy in verts_local]
    codes = [MplPath.MOVETO] + [MplPath.LINETO] * (len(verts) - 2) + [MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=PALE_BLUE,
                           edgecolor=PRIMARY, linewidth=1.0, zorder=6))
    # Red measuring tape across the waist.
    xa, ya = _pt(cx, cy, -0.52, -0.18, s)
    xb, yb = _pt(cx, cy, 0.52, -0.13, s)
    ax.plot([xa, xb], [ya, yb], color=THRESHOLD, linewidth=2.0, zorder=9)
    for ux in [-0.36, -0.18, 0.0, 0.18, 0.36]:
        x, y = _pt(cx, cy, ux, -0.15, s)
        ax.plot([x, x], [y - 0.05 * s, y + 0.05 * s], color=THRESHOLD,
                linewidth=0.8, zorder=10)


def add_box(ax, x, y, w, h, title, lines, *, fill=PALE_BLUE,
            edge="#7A7A7A", title_color=PRIMARY, result=None, icon=None):
    """Add a manuscript-style rounded information box in axes coordinates."""
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.006,rounding_size=0.012",
        linewidth=1.15, edgecolor=edge, facecolor=fill, zorder=3,
    )
    ax.add_patch(box)

    header_h = 0.29 * h
    header = FancyBboxPatch(
        (x, y + h - header_h), w, header_h,
        boxstyle="round,pad=0.006,rounding_size=0.012",
        linewidth=0, facecolor=LIGHT_BLUE, zorder=4,
    )
    ax.add_patch(header)
    # Square off the lower corners of the header while retaining a soft top.
    ax.add_patch(Rectangle(
        (x, y + h - header_h), w, 0.55 * header_h,
        linewidth=0, facecolor=LIGHT_BLUE, zorder=4,
    ))

    ax.text(
        x + 0.5 * w, y + h - 0.50 * header_h, title,
        ha="center", va="center", color=title_color,
        fontsize=11.2, fontweight="bold", zorder=5,
    )

    body_top = y + h - header_h - 0.010
    result_space = 0.060 if result else 0.010
    body_bottom = y + result_space
    body_mid = 0.5 * (body_top + body_bottom)
    text_x = x + (0.70 if icon else 0.50) * w
    ax.text(
        text_x, body_mid,
        "\n".join(lines), ha="center", va="center",
        fontsize=8.95 if icon else 9.6, color=TEXT_GREY,
        linespacing=1.28, zorder=5,
    )

    if icon:
        icon_cx = x + 0.21 * w
        icon_cy = body_mid
        icon_s = min(body_top - body_bottom, 0.34 * w * ASPECT)
        icon(ax, icon_cx, icon_cy, icon_s)

    if result:
        ax.plot(
            [x + 0.06 * w, x + 0.94 * w],
            [y + result_space, y + result_space],
            color=THRESHOLD, linewidth=1.15, zorder=5,
        )
        ax.text(
            x + 0.5 * w, y + 0.027, result,
            ha="center", va="center", fontsize=9.0,
            color=PRIMARY, fontweight="bold", linespacing=1.25, zorder=5,
        )
    return box


def add_arrow(ax, start, end, *, color=ARROW_GREY, lw=1.7,
              rad=0.0, dashed=False, double=False):
    style = "<->" if double else "-|>"
    arrow = FancyArrowPatch(
        start, end, arrowstyle=style, mutation_scale=12,
        linewidth=lw, color=color,
        linestyle=(0, (3, 3)) if dashed else "solid",
        connectionstyle=f"arc3,rad={rad}", shrinkA=2, shrinkB=2,
        zorder=2,
    )
    ax.add_patch(arrow)
    return arrow


def stage_label(ax, x, text):
    ax.text(
        x, 0.865, text.upper(), ha="center", va="center",
        fontsize=9.5, fontweight="bold", color="#666666",
        fontstretch="expanded",
    )


def main():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 10,
        "axes.labelsize": 10,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "legend.fontsize": 10,
        "legend.frameon": False,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    })

    fig, ax = plt.subplots(figsize=(15.6, 8.6))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(0.015, 0.965, "A", fontsize=22, fontweight="bold",
            ha="left", va="top", color="black")
    ax.text(
        0.5, 0.958,
        "Study overview: genetic prediction and application of brain 5hmC",
        ha="center", va="top", fontsize=17, color="black",
    )

    stage_label(ax, 0.145, "Reference cohort")
    stage_label(ax, 0.455, "Model construction")
    stage_label(ax, 0.805, "Downstream applications")

    source = (0.035, 0.565, 0.23, 0.245)
    en = (0.345, 0.605, 0.235, 0.205)
    otters = (0.345, 0.325, 0.235, 0.205)
    validation = (0.035, 0.185, 0.23, 0.205)
    ad = (0.665, 0.625, 0.30, 0.185)
    adsp = (0.665, 0.375, 0.30, 0.185)
    ukb = (0.665, 0.125, 0.30, 0.185)

    # Connectors are drawn first so boxes cleanly mask their endpoints.
    add_arrow(ax, (source[0] + source[2], 0.705), (en[0], 0.705))
    add_arrow(ax, (source[0] + source[2], 0.625), (otters[0], 0.445), rad=0.08)
    add_arrow(ax, (en[0] + en[2], 0.705), (ad[0], 0.715), rad=-0.02)
    add_arrow(ax, (otters[0] + otters[2], 0.425), (ad[0], 0.675), rad=-0.17)
    add_arrow(ax, (en[0] + en[2], 0.665), (adsp[0], 0.468), rad=0.12)
    add_arrow(ax, (en[0] + en[2], 0.635), (ukb[0], 0.218), rad=0.23)
    add_arrow(ax, (en[0], 0.645), (validation[0] + validation[2], 0.335), rad=0.22)
    add_arrow(
        ax, (0.4625, otters[1] + otters[3] + 0.006),
        (0.4625, en[1] - 0.006), dashed=True, double=True,
        color=NEUTRAL, lw=1.4,
    )
    ax.text(0.478, 0.567, "benchmark", fontsize=8.5, color="#777777",
            ha="left", va="center")

    add_box(
        ax, *source,
        "ROSMAP brain reference",
        [
            "n = 871 with matched genotype",
            "and brain 5hmC",
            "189,308 autosomal peaks",
            "cis-SNPs within ±1 Mb",
        ],
        fill=PALE_BLUE,
        icon=generated_illustration("brain"),
    )
    add_box(
        ax, *en,
        "Individual-level elastic net",
        [
            "α = 0.5; five-fold cross-validation",
            "2,059 predictable peaks",
            "CV-R² ≥ 0.10",
        ],
        fill=PALE_BLUE,
        icon=generated_illustration("network"),
    )
    add_box(
        ax, *otters,
        "Summary-statistic OTTERS",
        [
            "cis-5hmC-QTL summary statistics",
            "P+T · lassosum · SDPR · PRS-CS",
            "model p values combined by ACAT-O",
        ],
        fill=PALE_GREY,
        icon=generated_illustration("dna"),
    )
    add_box(
        ax, *validation,
        "ROSMAP model validation",
        [
            "Local SNP h² tracks CV-R²",
            "Predicted 5hmC preserves",
            "AD-phenotype associations",
        ],
        fill=PALE_GREY,
        icon=generated_illustration("statistics"),
    )
    add_box(
        ax, *ad,
        "AD GWAS summary statistics",
        [
            "OTTERS 5hmC-wide association study",
            "Bellenguez et al. 2022",
        ],
        result="Established AD loci: APOE · PICALM · MS4A · ADAM10",
        icon=generated_illustration("statistics"),
    )
    add_box(
        ax, *adsp,
        "ADSP individual-level testing",
        [
            "n = 9,732; predicted 5hmC",
            "AD case/control and CSF pTau",
        ],
        result="3 pTau peaks at FDR < 0.05: PDPR · ERBIN · chr6",
        icon=generated_illustration("cohort"),
    )
    add_box(
        ax, *ukb,
        "UK Biobank cross-trait transfer",
        [
            "n ≈ 308,884; predicted 5hmC",
            "association with body mass index",
        ],
        result="50 Bonferroni peaks; 90% within 100 kb of a BMI SNP",
        icon=generated_illustration("bmi"),
    )

    ax.text(
        0.5, 0.035,
        "Brain 5hmC reference  →  reusable genetic models  →  association studies without direct 5hmC profiling",
        ha="center", va="center", fontsize=10.2, color=PRIMARY,
    )

    fig.subplots_adjust(left=0.02, right=0.985, top=0.985, bottom=0.03)
    svg_path = OUTDIR / "study_overview_draft.svg"
    png_path = OUTDIR / "study_overview_draft.png"
    fig.savefig(svg_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(svg_path)
    print(png_path)


if __name__ == "__main__":
    main()
