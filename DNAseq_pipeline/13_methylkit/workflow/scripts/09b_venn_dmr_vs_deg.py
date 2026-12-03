"""Panel I of the overview page: genes with DMRs vs DEGs per comparison; top row = DMR anywhere in the gene
(promoter, exon or intron), bottom row = DMR in the promoter. Same gene sets as the overview sheet of step 09.
  -> results/09_venn_dmr_vs_deg/venn_dmr_vs_deg_<tiles>.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt

import plot_style as ps
from utils import load_degs, load_pairs

TILE = snakemake.wildcards.tiles  # noqa: F821
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
pairs = load_pairs(snakemake.input.pairs, snakemake.params.names)  # noqa: F821
degs = {c: set(d.index[d.is_DEG]) for c, d in load_degs(snakemake.config["deg"]).items()}  # noqa: F821
comps = [c for c in ps.COMPARISON_LABELS if c in pairs]

ps.apply(panel=True)
# 7.3 x 4.3 cm: rows = all gene-associated DMRs / promoter DMRs, columns = comparison;
# no set labels on the circles, the colours are explained once in the legend
fig, axes = plt.subplots(2, len(comps), figsize=ps.cm(7.3, 4.3), layout="constrained")
fig.get_layout_engine().set(w_pad=0.01, h_pad=0.01, wspace=0, hspace=0)
for r, kind in enumerate(["any", "promoter"]):
    for c, comp in enumerate(comps):
        p = pairs[comp]
        genes = set(p.gene_id) if kind == "any" else set(p.gene_id[p.relation_to_gene == "promoter"])
        v = ps.venn2_equal([genes, degs[comp]], set_labels=("", ""), ax=axes[r, c], set_colors=(ps.LIGHT, ps.GREEN))
        for t in filter(None, v.subset_labels):
            t.set_fontsize(8)
        if r == 0:
            axes[r, c].set_title(ps.COMPARISON_LABELS[comp], fontsize=8, pad=1)
    axes[r, 0].text(-0.08, 0.5, "whole gene" if kind == "any" else "promoter", transform=axes[r, 0].transAxes,
                    rotation=90, va="center", ha="center", fontsize=8)
fig.legend([plt.Rectangle((0, 0), 1, 1, color=ps.LIGHT), plt.Rectangle((0, 0), 1, 1, color=ps.GREEN)],
           ["genes with DMRs", "DEGs"], loc="outside upper center", ncol=2, frameon=False, fontsize=8,
           handlelength=0.7, handletextpad=0.3, columnspacing=0.8)
ps.save(fig, OUTDIR / f"venn_dmr_vs_deg_{TILE}.png", OUTDIR / f"venn_dmr_vs_deg_{TILE}.svg", tight=False)
