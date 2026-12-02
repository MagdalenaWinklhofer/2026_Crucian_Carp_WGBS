"""Expression heatmap of the genes with a DMR and DEG in the same comparison: DMR in the promoter, an exon or an intron (* = promoter).
Drawing code in dmr_heatmap.py.
  -> results/12_heatmap_whole_gene/heatmap_whole_gene_<tiles>.png/.svg, heatmap_whole_gene_<tiles>_tmm.tsv
"""
import dmr_heatmap

out = snakemake.output  # noqa: F821
dmr_heatmap.make(snakemake.input.xlsx, snakemake.wildcards.tiles, "any", snakemake.config,  # noqa: F821
                 out.png, out.svg, out.tsv)
