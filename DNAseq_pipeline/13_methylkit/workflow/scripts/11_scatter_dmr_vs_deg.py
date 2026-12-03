"""Panel K of the overview page: methylation difference (meth.diff) vs log2FC (RNA) of the DMR-DEG pairs of step 09
(one point per DMR and gene; marker = where the DMR lies in the gene). Promoter genes with inverse methylation and
expression (the staircase genes of step 14) are labelled.
  -> results/11_scatter_dmr_vs_deg/scatter_dmr_vs_deg_<tiles>.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import expression_utils as eu
import plot_style as ps

tile = snakemake.wildcards.tiles  # noqa: F821
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
comps = list(ps.COMPARISON_LABELS)
NAMES_SP = eu.gene_names(snakemake.config["functional_annotation"]["swissprot"])  # noqa: F821   gene symbols
REL_STYLE = [("intron", ps.LIGHT, "o"), ("exon", ps.MID, "s"), ("promoter", ps.DARK, "D")]
ps.apply(panel=True)
# Scatter: meth.diff vs log2FC of the DMR-DEG pairs
fig, axes = plt.subplots(1, len(comps), figsize=ps.cm(8.5, 4), sharey=True, sharex=True)
axes = list(np.atleast_1d(axes))
labels = []   # inverse promoter genes (upper left / lower right = the staircase genes of step 14)
for ax, comp in zip(axes, comps):
    m = pd.read_excel(snakemake.input.xlsx, sheet_name=f"{comp}_{tile}")  # noqa: F821
    ax.axhline(0, color="grey", lw=0.5)
    ax.axvline(0, color="grey", lw=0.5)
    for rel, col, mk in REL_STYLE:
        if len(s := m[m.relation_to_gene == rel]):
            ax.scatter(s["meth.diff"], s.log2FoldChange, s=8, color=col, marker=mk, label=rel.capitalize(),
                       edgecolor="k", linewidth=0.2, zorder=3)
    ax.set_title(f"{ps.COMPARISON_LABELS[comp]} (n = {len(m)})", fontsize=8, pad=2)
    ax.set_xticks([-20, 0, 20, 40])
    inv = m[(m.relation_to_gene == "promoter") & (np.sign(m["meth.diff"]) != np.sign(m.log2FoldChange))]
    for g, d in inv.groupby("gene_id"):
        lab = eu.symbol(NAMES_SP, g)
        labels.append((ax, g.split("-")[-1] if lab == "unknown" else lab,
                       list(zip(d["meth.diff"], d.log2FoldChange))))
axes[0].set_ylabel("log2FC (RNA)")
# fixed margins, so the frames line up with the hyper/hypo panel next to it on the overview page
ps.fix_axes_row(axes, left=1.25, bottom=ps.ROW4_MARGIN_BOTTOM, top=ps.ROW4_MARGIN_TOP)
fig.text(0.5, 0.02, "Methylation difference (%)", ha="center", va="bottom", size=8)
# gene labels (3 pt grey) right of the rightmost point of the gene, or left of the leftmost when there is no
# room; labels in one panel >= 0.08 axes heights apart; thin lines to every point of the gene
by_ax = {}
for ax, lab, pts in labels:
    to_ax = ax.transAxes.inverted()
    xy = np.array([to_ax.transform(ax.transData.transform(p)) for p in pts])
    right = xy[:, 0].max() + 0.05 + 0.025 * len(lab) <= 0.97   # 0.025 = approx. width of a 3 pt letter
    tx, ha = (xy[:, 0].max() + 0.05, "left") if right else (xy[:, 0].min() - 0.05, "right")
    by_ax.setdefault(ax, []).append([xy[:, 1].mean(), tx, ha, lab, pts])
for ax, items in by_ax.items():
    items.sort(key=lambda it: it[0])
    for i in range(1, len(items)):
        items[i][0] = max(items[i][0], items[i - 1][0] + 0.08)
    for ty, tx, ha, lab, pts in items:
        for k, p in enumerate(pts):
            ax.annotate(lab if k == 0 else "", xy=p, xycoords="data", xytext=(tx, min(max(ty, 0.04), 0.96)),
                        textcoords="axes fraction", size=3, color="dimgrey", ha=ha, va="center", zorder=4,
                        bbox=dict(fc="white", ec="none", pad=0.2),
                        arrowprops=dict(arrowstyle="-", lw=0.3, color="dimgrey", shrinkA=0, shrinkB=1.5))
# legend always lists all three region types, also when one of them has no point in the first panel
h = [plt.Line2D([], [], ls="", marker=mk, markersize=4, markerfacecolor=col, markeredgecolor="k",
                markeredgewidth=0.2) for _, col, mk in REL_STYLE]
fig.legend(h, ["Intron", "Exon", "Promoter"], loc="upper center", bbox_to_anchor=(0.55, 1.0), ncol=3,
           frameon=False, fontsize=8, handletextpad=0.1, columnspacing=0.8, borderaxespad=0.1)
ps.save(fig, OUTDIR / f"scatter_dmr_vs_deg_{tile}.png", OUTDIR / f"scatter_dmr_vs_deg_{tile}.svg", tight=False)

