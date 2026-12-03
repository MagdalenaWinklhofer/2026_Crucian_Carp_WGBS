"""Expression heatmap of all genes with a DMR (promoter, exon or intron; any of the three comparisons; step 03
pairs), regardless of DEG status. Only the expression pattern: TMM-normalised counts, z-scored per gene across the
12 samples, genes clustered (average linkage, Euclidean distance), samples in the fixed order N, A, R as in 12/13; no gene names, no values in
the cells. Genes below expression min_total_counts or without variance across the samples are left out.
  -> results/12_heatmap_whole_gene/heatmap_all_dmr_genes_<tiles>.png/.svg, heatmap_all_dmr_genes_<tiles>_tmm.tsv
"""
from pathlib import Path

import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.patches import Patch

import expression_utils as eu
import plot_style as ps
from utils import load_pairs

TILE = snakemake.wildcards.tiles  # noqa: F821
out = snakemake.output  # noqa: F821
cfg = snakemake.config  # noqa: F821
pairs = load_pairs(snakemake.input.pairs, snakemake.params.names)  # noqa: F821
genes = sorted(set().union(*(set(d.gene_id) for d in pairs.values())))
expr = eu.tmm_expression(cfg["expression"]["counts"], cfg["expression"]["min_total_counts"]).reindex(genes).dropna()
expr = expr[expr.std(axis=1) > 0]
expr.to_csv(out.tsv, sep="\t")

ps.apply()
female = sns.color_palette("hls", 8)[0]
W, H = 12.0, 16.0
g = sns.clustermap(expr, cmap="vlag", z_score=0, center=0, figsize=ps.cm(W, H), xticklabels=True,
                   yticklabels=False, col_cluster=False, dendrogram_ratio=(0.12, 0.005),
                   rasterized=True)   # samples in the fixed order N, A, R (eu.SAMPLE_ORDER), as in 12 / 13
for coll in g.ax_row_dendrogram.collections:   # thousands of genes: thin lines, otherwise a solid black block
    coll.set_linewidth(0.15)
g.gs.update(left=0.02, right=1 - 2.0 / W, bottom=1.0 / H, top=1 - 0.15 / H)
hm = g.ax_heatmap.get_position()
g.ax_cbar.set_position([1 - 1.1 / W, hm.y0 + hm.height * 0.35, 0.25 / W, hm.height * 0.3])
g.ax_cbar.tick_params(labelsize=7, pad=1, length=2)
g.ax_cbar.set_title("z-score", fontsize=8, loc="center", pad=4)
g.ax_heatmap.set_xlabel("Samples", fontsize=8, labelpad=2)
g.ax_heatmap.set_ylabel(f"Genes with DMRs (n = {len(expr):,})", fontsize=8, labelpad=4)
g.ax_heatmap.tick_params(axis="x", labelsize=8, pad=1, length=0)
for lab in g.ax_heatmap.get_xticklabels():
    lab.set_color(female if eu.SEX.get(lab.get_text()) == "F" else "black")
cb = g.ax_cbar.get_position()   # sample-label legend right under the z-score colour bar
g.figure.legend([Patch(facecolor="black"), Patch(facecolor=female)], ["male", "female"], title="Sample labels",
                loc="upper left", bbox_to_anchor=(1 - 1.8 / W, cb.y0 - 0.5 / H), ncol=1, frameon=False, fontsize=7,
                title_fontsize=7, handlelength=1, alignment="left", borderaxespad=0)
Path(out.png).parent.mkdir(parents=True, exist_ok=True)
g.figure.savefig(out.svg, dpi=ps.DPI)   # exact page size; heatmap cells rasterised in the SVG
g.figure.savefig(out.png, dpi=ps.DPI)
plt.close(g.figure)
print(f"{TILE}: {len(expr)} of {len(genes)} genes with DMRs in the heatmap")
