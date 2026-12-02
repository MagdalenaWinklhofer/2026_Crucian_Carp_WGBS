"""Panel E of the overview page: Venn of the genes with DMRs (promoter, exon or intron; step 03 pairs) between the
three comparisons.
  -> results/05_venn_dmr_genes/venn_dmr_genes_<tiles>.png/.svg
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
sets = [set(pairs[c].gene_id) for c in COMPS]

ps.apply()
fig, ax = plt.subplots(figsize=ps.cm(3.6, 3.4), layout="constrained")
v = venn3(sets, set_labels=[ps.COMPARISON_LABELS[c] for c in COMPS], set_colors=(ps.DARK,) * 3, ax=ax)
venn3_circles(sets, linewidth=0.3, color="black", ax=ax)
for t in filter(None, v.subset_labels):
    t.set_fontsize(6)
for t in filter(None, v.set_labels):
    t.set_fontsize(8)
ps.save(fig, OUTDIR / f"venn_dmr_genes_{TILE}.png", OUTDIR / f"venn_dmr_genes_{TILE}.svg", tight=False)
