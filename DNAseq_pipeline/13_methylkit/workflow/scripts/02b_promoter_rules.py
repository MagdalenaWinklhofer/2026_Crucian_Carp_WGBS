"""Genes per promoter rule (with / without 5' UTR) from promoter_summary.tsv (step 02): vertical bars, rule on the
x-axis, number of genes on the y-axis. Panel B of the overview page (00).
  -> results/02_promoter_rules/promoter_rules.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import plot_style as ps

OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
pcfg = snakemake.config["promoter"]  # noqa: F821
summary = pd.read_csv(snakemake.input.summary, sep="\t", comment="#").dropna(subset=["n_genes"])  # noqa: F821
summary["has_utr"] = summary.has_utr.astype(str).str.lower() == "true"
# left to right: with, without 5' UTR (reindex, not .loc: .loc[[True, False]] is read as a boolean row mask)
n_genes = summary.set_index("has_utr").n_genes.reindex([True, False], fill_value=0).astype(int)

ps.apply(panel=True)
fig, ax = plt.subplots(figsize=ps.cm(4.2, 4.35))
x = np.arange(2)
ax.bar(x, n_genes, color=[ps.LIGHT, ps.MID], width=0.6)
for xi, n in zip(x, n_genes):
    ax.text(xi, n, f"{n:,}", ha="center", va="bottom", size=8)
ax.set_xticks(x, [f"5' UTR\n+ {pcfg['with_utr_bp']:,} bp", f"no 5' UTR\n+ {pcfg['without_utr_bp']:,} bp"])
ax.tick_params(axis="x", length=0)
ax.set_ylim(0, n_genes.max() * 1.18)
ax.set_yticks([0, 10000, 20000], ["0", "10,000", "20,000"])
ax.set_ylabel("Number of genes")
ax.grid(axis="x", visible=False)
# fixed margins (cm) so the frame lines up with the other panels of row 1
ps.fix_axes(ax, left=1.45, right=0.1, bottom=ps.ROW1_MARGIN_BOTTOM, top=ps.ROW1_MARGIN_TOP)
ps.save(fig, OUTDIR / "promoter_rules.png", OUTDIR / "promoter_rules.svg", tight=False)
print(n_genes.to_string())
