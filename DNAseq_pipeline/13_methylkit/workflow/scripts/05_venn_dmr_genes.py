"""Panel E of the overview page: Venn of the genes with DMRs (promoter, exon or intron; step 03 pairs) between the
three comparisons.
Plus a 2 x 2 grid (overview panel H, next to the region bars G, 3.6 x 4 cm): one small Venn per gene region (promoter, exon,
intron) and a key Venn naming the comparisons: genes with a DMR in that
region of the gene (relation_to_gene of the step 03 pairs), i.e. whether a gene shared between comparisons has its
DMRs in the same region. A gene with DMRs in several regions counts in each of those Venns.
  -> results/05_venn_dmr_genes/venn_dmr_genes_<tiles>.png/.svg
  -> results/05_venn_dmr_genes/venn_dmr_genes_regions_<tiles>.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib_venn import venn3, venn3_circles

import plot_style as ps
from utils import load_pairs

TILE = snakemake.wildcards.tiles  # noqa: F821
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
pairs = load_pairs(snakemake.input.pairs, snakemake.params.names)  # noqa: F821
COMPS = [c for c in ps.COMPARISON_LABELS if c in pairs]
REGIONS = ["promoter", "exon", "intron"]


def venn(sets, ax, title=None):
    v = venn3(sets, set_labels=[ps.COMPARISON_LABELS[c] for c in COMPS], set_colors=(ps.DARK,) * 3, ax=ax)
    venn3_circles(sets, linewidth=0.3, color="black", ax=ax)
    for t in filter(None, v.subset_labels):
        t.set_fontsize(6)
    for t in filter(None, v.set_labels):
        t.set_fontsize(8)
    if title:
        ax.set_title(title, fontsize=8, weight="bold", pad=4)


ps.apply(panel=True)
fig, ax = plt.subplots(figsize=ps.cm(3.6, 3.4), layout="constrained")
venn([set(pairs[c].gene_id) for c in COMPS], ax)
ps.save(fig, OUTDIR / f"venn_dmr_genes_{TILE}.png", OUTDIR / f"venn_dmr_genes_{TILE}.svg", tight=False)

# 2 x 2 grid (overview panel H): promoter, exon, intron, and a key with the comparison names
fig, axs = plt.subplots(2, 2, figsize=ps.cm(3.6, 4.0), gridspec_kw=dict(left=0.01, right=0.99, bottom=0.01, top=0.93,
                                                                         wspace=0.08, hspace=0.18))
for ax, region in zip(axs.flat, REGIONS):
    sets = [set(pairs[c].gene_id[pairs[c].relation_to_gene == region]) for c in COMPS]
    v = venn3(sets, set_labels=None, set_colors=(ps.DARK,) * 3, ax=ax)
    venn3_circles(sets, linewidth=0.3, color="black", ax=ax)
    for t in filter(None, v.subset_labels):
        t.set_fontsize(4.5)
    ax.set_title(region.capitalize(), fontsize=6, weight="bold", pad=1)
key = axs.flat[-1]   # key: equal circles, comparison names inside, same positions as in the Venns
k = venn3((1,) * 7, set_labels=None, set_colors=(ps.LIGHT,) * 3, ax=key)
venn3_circles((1,) * 7, linewidth=0.3, color="black", ax=key)
for t in filter(None, k.subset_labels):
    t.set_text("")
for sid, c in zip(("100", "010", "001"), COMPS):
    k.get_label_by_id(sid).set_text(ps.COMPARISON_LABELS[c].replace(" to ", "\nto "))
    k.get_label_by_id(sid).set_fontsize(4.5)
    k.get_label_by_id(sid).set_linespacing(0.9)
key.set_title("Comparisons", fontsize=6, weight="bold", pad=1)
ps.save(fig, OUTDIR / f"venn_dmr_genes_regions_{TILE}.png", OUTDIR / f"venn_dmr_genes_regions_{TILE}.svg",
        tight=False)
