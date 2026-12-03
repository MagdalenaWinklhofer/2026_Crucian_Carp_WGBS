"""Overview page per plotted tile size (config plot_tiles): the finished panel SVGs on one A4 page (minus 2.5 cm
margins), runs last. Panel letters in page order: A-G = steps 01-07, H = second figure of step 05, I-K = 09-11.
The UpSet plot of step 08 is not on the page (its own file only).
  -> results/00_plot_overview/overview_<tiles>.svg and .png (rendered with cairosvg, 400 dpi)

  row 1   A gene length of all genes (01)   B promoter rules (02)   C DMR tiles and their genes (03)
  row 2   D genes per number of DMRs per gene (04)   E Venn of genes with DMRs (05)
  row 3   F gene length: all genes vs genes with DMRs (06)   G DMR region bars (07)
          H Venn of genes with DMRs per gene region: promoter / exon / intron (05)
  row 4   I genes with DMRs vs DEGs, Venn (09)   J hyper/hypo DMRs (10)
  row 5   K methylation difference vs log2FC of DMR + DEG genes (11)

To add a panel: add its SVG to the rule's input in the Snakefile, to the standalone paths below and a line to
LAYOUT.
Standalone: python workflow/scripts/00_plot_overview.py results 300bp
"""
import sys
from pathlib import Path

import plot_style as ps
from utils import overview_page, svg_to_png

LAYOUT = [[("A", "gene_length_all"), ("B", "promoter_rules"), ("C", "tiles_genes")],
          [("D", "genes_with_dmr"), ("E", "venn_dmr_genes", {"valign": "center"})],   # E centred next to D
          [("F", "gene_length"), ("G", "region_bars"), ("H", "venn_regions", {"valign": "center"})],
          [("I", "venn_dmr_deg"), ("J", "hyper_hypo")],
          [("K", "scatter_dmr_deg")]]
# background tint: what a panel counts (C shows both and is the key); see plot_style.TILE_BG / GENE_BG
TILES = ["region_bars"]
GENES = ["gene_length_all", "promoter_rules", "genes_with_dmr", "venn_dmr_genes", "venn_regions", "gene_length",
         "venn_dmr_deg", "hyper_hypo", "scatter_dmr_deg"]
BACKGROUNDS = {**{p: ps.TILE_BG for p in TILES}, **{p: ps.GENE_BG for p in GENES}}

if "snakemake" in globals():
    overview_page(dict(snakemake.input), LAYOUT, snakemake.output.svg, BACKGROUNDS)  # noqa: F821
    svg_to_png(snakemake.output.svg, snakemake.output.png, ps.DPI, ps.FONT_DIRS)  # noqa: F821
else:
    res, t = Path(sys.argv[1]), sys.argv[2]
    overview_page({"gene_length_all": res / "01_gene_length_all/gene_length_distribution.svg",
                   "promoter_rules": res / "02_promoter_rules/promoter_rules.svg",
                   "tiles_genes": res / f"03_dmr_tiles_genes/dmr_tiles_genes_{t}.svg",
                   "genes_with_dmr": res / f"04_dmrs_per_gene/dmrs_per_gene_{t}.svg",
                   "venn_dmr_genes": res / f"05_venn_dmr_genes/venn_dmr_genes_{t}.svg",
                   "venn_regions": res / f"05_venn_dmr_genes/venn_dmr_genes_regions_{t}.svg",
                   "gene_length": res / f"06_gene_length_dmr/gene_length_dmr_{t}.svg",
                   "region_bars": res / f"07_dmr_region_bars/dmr_region_bars_{t}.svg",
                   "venn_dmr_deg": res / f"09_venn_dmr_vs_deg/venn_dmr_vs_deg_{t}.svg",
                   "hyper_hypo": res / f"10_hyper_hypo/hyper_hypo_{t}.svg",
                   "scatter_dmr_deg": res / f"11_scatter_dmr_vs_deg/scatter_dmr_vs_deg_{t}.svg"},
                  LAYOUT, res / f"00_plot_overview/overview_{t}.svg", BACKGROUNDS)
