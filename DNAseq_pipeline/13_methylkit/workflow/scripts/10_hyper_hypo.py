"""Panel J of the overview page: genes with hyper- and hypomethylated DMR tiles per comparison (counts genes, not
tiles; step 03 pairs). Each gene once per comparison: hyper = only hypermethylated tiles, hypo = only hypomethylated
tiles, both = hyper and hypo tiles. Frame aligned with the scatter next to it (11).
  -> results/10_hyper_hypo/hyper_hypo_<tiles>.png/.svg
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
status = {c: pairs[c].groupby("gene_id").direction.agg(lambda d: "both" if d.nunique() > 1 else d.iloc[0])
          for c in COMPS}
counts = {s: [int((status[c] == s).sum()) for c in COMPS] for s in ["hyper", "hypo", "both"]}

ps.apply(panel=True)
fig, ax = plt.subplots(figsize=ps.cm(4.6, 4), layout="constrained")
x, w = np.arange(len(COMPS)), 0.28
for k, (st, col) in enumerate([("hyper", ps.LIGHT), ("hypo", ps.MID), ("both", ps.PALE)]):
    bars = ax.bar(x + (k - 1) * w, counts[st], width=w, color=col, label=st)
    ax.bar_label(bars, fontsize=8 if st != "both" else 7, padding=1)
ax.set_xticks(x, [ps.COMPARISON_LABELS[c] for c in COMPS])
ax.set_ylabel("Genes with DMRs")
ax.tick_params(axis="y", pad=1)
ax.set_ylim(0, max(max(v) for v in counts.values()) * 1.2)
ax.grid(axis="x", visible=False)
ps.fix_axes(ax, left=1.3, bottom=ps.ROW4_MARGIN_BOTTOM, top=ps.ROW4_MARGIN_TOP)
ps.legend_above(fig, 0.6, ncol=3, columnspacing=0.8, borderaxespad=0.1)
ps.save(fig, OUTDIR / f"hyper_hypo_{TILE}.png", OUTDIR / f"hyper_hypo_{TILE}.svg", tight=False)
