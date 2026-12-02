"""Panel F of the overview page: gene length of all annotated genes (green) and of genes with DMRs (any
comparison; step 03 pairs), each as % of its own genes per log10 bin. The distribution of all genes with its median
is panel A (01).
  -> results/06_gene_length_dmr/gene_length_dmr_<tiles>.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import plot_style as ps
from utils import load_pairs

TILE = snakemake.wildcards.tiles  # noqa: F821
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
pairs = load_pairs(snakemake.input.pairs, snakemake.params.names)  # noqa: F821
lengths = pd.read_csv(snakemake.input.lengths, sep="\t").set_index("gene_id").gene_length  # noqa: F821
dmr_genes = sorted(set().union(*(set(p.gene_id) for p in pairs.values())))

ps.apply()
fig, ax = plt.subplots(figsize=ps.cm(6.1, 4.35))
all_log = np.log10(lengths.dropna())
dmr_log = np.log10(lengths.reindex(dmr_genes).dropna())
bins = np.linspace(all_log.min(), all_log.max(), 41)
ax.hist(all_log, bins=bins, weights=np.full(len(all_log), 100 / len(all_log)), color=ps.GREEN,
        edgecolor="white", linewidth=0.2, label=f"all genes ({len(all_log):,})")
ax.hist(dmr_log, bins=bins, weights=np.full(len(dmr_log), 100 / len(dmr_log)), color=ps.LIGHT, alpha=0.75,
        edgecolor="white", linewidth=0.2, label=f"with DMRs in any comparison ({len(dmr_log):,})")
ax.set_xticks([2, 3, 4, 5], ["0.1", "1", "10", "100"])   # log10(bp) -> kb
ax.set_xlabel("Gene length (kb)")
ax.set_ylabel("Genes (%)")
ax.set_ylim(0, ax.get_ylim()[1] * 1.1)
ps.fix_axes(ax, left=1.2, bottom=ps.ROW_MARGIN_BOTTOM + 0.35)
ps.legend_above(fig, 0.55, ncol=1, labelspacing=0.1, borderaxespad=0.05)
ps.save(fig, OUTDIR / f"gene_length_dmr_{TILE}.png", OUTDIR / f"gene_length_dmr_{TILE}.svg", tight=False)
