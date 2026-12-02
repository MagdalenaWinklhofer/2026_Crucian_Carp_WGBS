"""Expression heatmap of the genes with a DMR and DEG in the same comparison: DMR in the promoter; extra colour strip = quadrant in the scatter (panel K).
Drawing code in dmr_heatmap.py.
  -> results/13_heatmap_promoter/heatmap_promoter_<tiles>.png/.svg, heatmap_promoter_<tiles>_tmm.tsv
"""
import dmr_heatmap

out = snakemake.output  # noqa: F821
dmr_heatmap.make(snakemake.input.xlsx, snakemake.wildcards.tiles, "promoter", snakemake.config,  # noqa: F821
                 out.png, out.svg, out.tsv)
