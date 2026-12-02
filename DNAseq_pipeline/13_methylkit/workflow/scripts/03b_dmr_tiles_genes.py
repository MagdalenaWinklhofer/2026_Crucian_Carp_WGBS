"""DMR tiles found and the genes they belong to, per comparison and tile size. Panel C of the overview page (00).

Tiles = all methylKit DMR tiles (DMR windows of the tile size, any region, step 07); genes = genes with >= 1 DMR in
their promoter, an exon or an intron (step 03 gene pairs). Same numbers as the legends of the DMR region bars (07)
and of the DMRs-per-gene panel (04).
  -> results/03_dmr_tiles_genes/dmr_tiles_genes_<tiles>.png/.svg (plotted tile sizes, config plot_tiles),
     dmr_tiles_genes.tsv (all tile sizes)
"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

import plot_style as ps
from utils import comp_of, tile_of

OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)

rows = []
for tsv, pairs, name in zip(snakemake.input.tsv, snakemake.input.pairs, snakemake.params.names):  # noqa: F821
    p = pd.read_csv(pairs, sep="\t")
    genes = p.gene_id[p.gene_id.notna() & (p.gene_id != "")]
    rows.append({"dataset": name, "comparison": comp_of(name), "tiles": tile_of(name),
                 "dmr_tiles": len(pd.read_csv(tsv, sep="\t")), "genes_with_dmr": genes.nunique()})
summary = pd.DataFrame(rows)
summary.to_csv(OUTDIR / "dmr_tiles_genes.tsv", sep="\t", index=False)

ps.apply()
COLS = [ps.MID, ps.LIGHT, ps.PALE]   # comparison colours as in the region bars (07) and DMRs per gene (04)
for tile, d in summary[summary.tiles.isin(snakemake.params.plot_tiles)].groupby("tiles"):  # noqa: F821
    d = d.set_index("comparison").reindex([c for c in ps.COMPARISON_LABELS if c in set(d.comparison)])
    fig, ax = plt.subplots(figsize=ps.cm(6.0, 4.35))
    # left group: DMR tiles, right group: genes; each group on the background tint used for tile / gene panels on
    # the overview page, so this panel is the colour key of the page
    bw = 0.8 / len(d)
    for g, (col, bg) in enumerate([("dmr_tiles", ps.TILE_BG), ("genes_with_dmr", ps.GENE_BG)]):
        ax.axvspan(g - 0.5, g + 0.5, color=bg, lw=0, zorder=0)
        for i, (comp, n) in enumerate(d[col].items()):
            xi = g + (i - (len(d) - 1) / 2) * bw
            ax.bar(xi, n, width=bw, color=COLS[i], edgecolor="white", linewidth=0.5, zorder=2,
                   label=ps.COMPARISON_LABELS[comp] if g == 0 else None)
            ax.text(xi, n, f" {n:,}", rotation=90, ha="center", va="bottom", size=8, zorder=3)
    ax.annotate("", xy=(0.59, d.dmr_tiles.max() * 0.7), xytext=(0.41, d.dmr_tiles.max() * 0.7),
                arrowprops=dict(arrowstyle="->", color="dimgrey", lw=0.8), zorder=3)
    ax.set_xlim(-0.5, 1.5)
    ax.set_xticks([0, 1], [f"DMR tiles\n({int(tile[:-2]):,} bp windows)", "genes\nwith DMRs"])
    ax.tick_params(axis="x", length=0)
    ax.set_ylim(0, d.dmr_tiles.max() * 1.4)   # room for the rotated counts
    ax.set_ylabel("Number")
    ax.grid(axis="x", visible=False)
    ax.set_axisbelow(True)
    ps.fix_axes(ax, left=1.25, right=0.1, bottom=ps.ROW1_MARGIN_BOTTOM, top=ps.ROW1_MARGIN_TOP)
    fig.legend(loc="upper center", bbox_to_anchor=(0.55, 1.0), ncol=3, frameon=False, fontsize=8, handlelength=0.7,
               handletextpad=0.3, columnspacing=0.6, borderaxespad=0.1)
    ps.save(fig, OUTDIR / f"dmr_tiles_genes_{tile}.png", OUTDIR / f"dmr_tiles_genes_{tile}.svg", tight=False)
print(summary.to_string(index=False))
