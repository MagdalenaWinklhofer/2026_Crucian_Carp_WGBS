"""Shared figure style, matching the notebooks (steps 6-14) of the earlier bwameth workflow:
seaborn whitegrid / paper context, 8 pt Calibri, sizes in cm, blue-grey palette,
saved as SVG + PNG (400 dpi, tight bounding box)."""
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib import font_manager

LIGHT = "#99B1BD"   # main bar/fill colour (7_, 10_)
MID = "#778899"     # second colour (10_)
DARK = "#1A4870"    # accent (7_ venn)
PALE = "#DCE4E8"
GREEN = "#AFD198"   # RNA / DEG colour (11_, 12_ RNAseq; DMR vs DEG venn)

REGION_COLORS = {"promoter": DARK, "exon": MID, "intron": LIGHT, "intergenic": PALE}

# methylKit file name -> comparison label as used in the other DNAseq figures
COMPARISON_LABELS = {"AvsN": "N to A", "RvsN": "N to R", "RvsA": "A to R"}
# comparison colours of the 8_ notebook (heatmap row colours, staircase stems)
COMPARISON_COLORS = {"AvsN": "#DE8F05", "RvsN": "#029E73", "RvsA": "#0173B2"}
COMPARISON_LONG = {"AvsN": "Normoxia to\nAnoxia", "RvsN": "Normoxia to\nReoxygenation",
                   "RvsA": "Anoxia to\nReoxygenation"}


DPI = 400   # resolution of all PNG files (overview page too)
FONT = "Calibri"
# Calibri is a Windows font; under WSL it is read from the Windows font folder (not copied into the project)
FONT_DIRS = [Path("/mnt/c/Windows/Fonts"), Path.home() / ".fonts", Path("/usr/share/fonts")]


def _register_font():
    """Make Calibri known to matplotlib; returns False (default font is kept) if no font file is found."""
    if any(f.name == FONT for f in font_manager.fontManager.ttflist):
        return True
    files = [p for d in FONT_DIRS if d.is_dir() for p in d.rglob("calibri*.ttf")]
    for p in files:
        font_manager.fontManager.addfont(str(p))
    if not files:
        warnings.warn(f"{FONT} not found in {[str(d) for d in FONT_DIRS]}; using the default font")
    return bool(files)


def apply(panel=False):
    """panel=True: overview panels (01-11): grid lines kept but no white plot area (transparent; the overview page
    makes the figure background transparent too, so the panel tint shows through), grid, frame and ticks a little
    darker so they stay visible on the tint; bars without edges. Otherwise seaborn whitegrid (staircase, heatmaps)."""
    rc = {"axes.labelsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
          "legend.fontsize": 8, "legend.title_fontsize": 8, "axes.titlesize": 8,
          "svg.fonttype": "none"}
    if _register_font():
        rc.update({"font.family": "sans-serif", "font.sans-serif": [FONT, "DejaVu Sans"]})
    if panel:
        rc.update({"axes.facecolor": "none", "grid.color": "0.72", "grid.linewidth": 0.5, "patch.edgecolor": "none",
                   "axes.edgecolor": "0.3", "axes.linewidth": 0.6, "xtick.bottom": True, "ytick.left": True,
                   "xtick.color": "0.15", "ytick.color": "0.15", "xtick.major.size": 2, "ytick.major.size": 2,
                   "xtick.major.width": 0.6, "ytick.major.width": 0.6})
    sns.set_theme(style="whitegrid", context="paper", rc=rc)


def cm(w, h):
    return (w / 2.54, h / 2.54)


# panels that sit side by side on the overview page share these vertical margins (cm), so their plot frames
# line up: same figure height + same bottom/top margin = same frame height and position
ROW_MARGIN_BOTTOM, ROW_MARGIN_TOP = 0.65, 0.75


def fix_axes(ax, left, right=0.1, bottom=ROW_MARGIN_BOTTOM, top=ROW_MARGIN_TOP):
    """Place ax with fixed margins in cm (turns off automatic layout for its figure)."""
    fix_axes_row([ax], left, right, bottom, top)


def fix_axes_row(axs, left, right=0.1, bottom=ROW_MARGIN_BOTTOM, top=ROW_MARGIN_TOP, gap=0.15):
    """Place axes side by side with fixed margins and gaps in cm (no automatic layout)."""
    fig = axs[0].figure
    fig.set_layout_engine("none")
    w, h = fig.get_size_inches() * 2.54
    aw = (w - left - right - gap * (len(axs) - 1)) / len(axs)
    for i, ax in enumerate(axs):
        ax.set_position([(left + i * (aw + gap)) / w, bottom / h, aw / w, (h - bottom - top) / h])


# overview row 1 (A gene length, B promoter rules, C DMR tiles and genes): 4.35 cm tall, room for C's two-line
# legend above and two-line x labels below
ROW1_MARGIN_BOTTOM, ROW1_MARGIN_TOP = ROW_MARGIN_BOTTOM + 0.35, ROW_MARGIN_TOP

# overview background tints: panels counting DMR tiles vs. panels counting genes
TILE_BG = "#ECECEA"   # light warm grey
GENE_BG = "#F6F0EA"   # very faint pastel brown (not green: green is used for all genes / DEGs inside the panels)

# last overview row (hyper/hypo + methylation-vs-expression scatter): room for x title below, legend + titles above
ROW4_MARGIN_BOTTOM, ROW4_MARGIN_TOP = 0.95, 1.0


def legend_above(fig, x, **kw):
    """Figure legend centred at x (figure fraction) along the top edge, as used by the overview panels."""
    fig.legend(loc="upper center", bbox_to_anchor=(x, 1.0), frameon=False, fontsize=8, handlelength=0.7,
               handletextpad=0.3, **kw)


def save(fig, png, svg, tight=True):
    """tight=False keeps the exact figsize (for figures with a fixed size limit)."""
    bbox = "tight" if tight else None
    fig.savefig(svg, bbox_inches=bbox)
    fig.savefig(png, dpi=DPI, bbox_inches=bbox)
    plt.close(fig)


def venn2_equal(sets, set_labels, ax, set_colors):
    """Unweighted 2-set Venn (equal circles, true counts as labels) - replaces
    matplotlib_venn.venn2_unweighted, which fails in matplotlib-venn >= 1.0."""
    from matplotlib_venn import venn2

    a, b = (set(s) for s in sets)
    v = venn2(subsets=(1, 1, 1), set_labels=set_labels, ax=ax, set_colors=set_colors, alpha=1)
    for rid, n in zip(("10", "01", "11"), (len(a - b), len(b - a), len(a & b))):
        if v.get_label_by_id(rid) is not None:
            v.get_label_by_id(rid).set_text(f"{n:,}")
    return v
