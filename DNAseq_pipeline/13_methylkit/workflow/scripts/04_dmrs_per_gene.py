"""Panel D of the overview page: genes per number of DMRs per gene (every value from 1 to the maximum), one bar per
comparison in the colours of the DMR region bars (07); log y so that the few genes with many DMRs show.
Genes = genes with >= 1 DMR in their promoter, an exon or an intron (step 03 pairs).
  -> results/04_dmrs_per_gene/dmrs_per_gene_<tiles>.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import plot_style as ps
from utils import load_pairs

TILE = snakemake.wildcards.tiles  # noqa: F821
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
pairs = load_pairs(snakemake.input.pairs, snakemake.params.names)  # noqa: F821
COMPS = [c for c in ps.COMPARISON_LABELS if c in pairs]
per_gene = {c: pairs[c].groupby("gene_id").size() for c in COMPS}

ps.apply()
fig, ax = plt.subplots(figsize=ps.cm(12.2, 4.35))   # + Venn of genes with DMRs (05, 3.6 cm) = page width
mx = max(p.max() for p in per_gene.values())
x, bw = np.arange(1, mx + 1), 0.8 / len(COMPS)
for i, (c, col) in enumerate(zip(COMPS, [ps.MID, ps.LIGHT, ps.PALE])):
    k = per_gene[c].value_counts().reindex(x, fill_value=0)
    xs = x + (i - (len(COMPS) - 1) / 2) * bw
    ax.bar(xs, k.values, width=bw, color=col, edgecolor="white", linewidth=0.5,
           label=f"{ps.COMPARISON_LABELS[c]} (n = {len(per_gene[c]):,})")
    for xi, n in zip(xs, k.values):
        ax.text(xi, max(n, 1), f" {n:,}", rotation=90, ha="center", va="bottom", size=8)
ax.set_yscale("log")
ax.set_ylim(0.8, max(len(p) for p in per_gene.values()) * 12)   # room for the counts above the bars
ax.set_yticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
ax.yaxis.set_minor_locator(plt.NullLocator())
ax.set_xticks(x, [str(v) for v in x])
ax.set_xlabel("DMRs per gene", labelpad=1)
ax.set_ylabel("Genes with DMRs")
ax.grid(axis="x", visible=False)
ax.tick_params(axis="x", length=0)
ax.tick_params(axis="y", pad=1)
ax.yaxis.labelpad = 2
ps.legend_above(fig, 0.55, ncol=3, columnspacing=0.6, borderaxespad=0.1)
ps.fix_axes(ax, left=1.25, bottom=ps.ROW_MARGIN_BOTTOM + 0.35)
ps.save(fig, OUTDIR / f"dmrs_per_gene_{TILE}.png", OUTDIR / f"dmrs_per_gene_{TILE}.svg", tight=False)
