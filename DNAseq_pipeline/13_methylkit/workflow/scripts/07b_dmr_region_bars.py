"""Panel G of the overview page: DMR genomic regions (promoter / exon / intron / intergenic) from the annotated DMRs
of step 07, one figure per plotted tile size (config plot_tiles).

dmr_region_bars_<tiles>.png/.svg: x = region type, one bar per comparison (N to A, N to R, A to R), labelled with
number and % of that comparison's DMRs; the legend gives n per comparison.
dmr_region_summary.tsv: the same counts, also split by hyper/hypo.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import plot_style as ps
from utils import comp_of, tile_of, tile_sorted

OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
CATS = list(ps.REGION_COLORS)

rows = []
for f, n in zip(snakemake.input.tsv, snakemake.params.names):  # noqa: F821
    d = pd.read_csv(f, sep="\t")
    for direction, sub in [("all", d), ("hyper", d[d.direction == "hyper"]), ("hypo", d[d.direction == "hypo"])]:
        vc = sub.region.value_counts().reindex(CATS, fill_value=0)
        rows += [{"dataset": n, "comparison": ps.COMPARISON_LABELS.get(comp_of(n), comp_of(n)),
                  "tiles": f"{int(tile_of(n)[:-2]):,} bp tiles", "tag": tile_of(n), "direction": direction,
                  "region": c, "n_dmr": int(vc[c]), "percent": round(100 * vc[c] / max(len(sub), 1), 1)} for c in CATS]
summary = pd.DataFrame(rows)
summary.drop(columns="tag").to_csv(snakemake.output.tsv, sep="\t", index=False)  # noqa: F821

comps = [c for c in ps.COMPARISON_LABELS.values() if c in set(summary.comparison)]
comps += sorted(set(summary.comparison) - set(comps))
ps.apply(panel=True)
OUTDIR.mkdir(parents=True, exist_ok=True)
for tag in tile_sorted(set(summary.tag) & set(snakemake.params.plot_tiles)):  # noqa: F821
    s = summary[(summary.tag == tag) & (summary.direction == "all")]
    fig, ax = plt.subplots(figsize=ps.cm(6.3, 4))
    width = 0.8 / len(comps)
    for i, (comp, col) in enumerate(zip(comps, [ps.MID, ps.LIGHT, ps.PALE])):
        sc = s[s.comparison == comp].set_index("region").reindex(CATS)
        x = np.arange(len(CATS)) + (i - (len(comps) - 1) / 2) * width
        ax.bar(x, sc.n_dmr, width=width, color=col, linewidth=0,
               label=f"{comp} ({int(sc.n_dmr.sum()):,})")   # short: G is 6.3 cm wide (H next to it)
        for xi, n, p in zip(x, sc.n_dmr, sc.percent):
            # count in black on the bar, percentage in grey directly above it (offset = measured count length)
            t = ax.text(xi, n, f" {n:,}", rotation=90, ha="center", va="bottom", size=8)
            length_pt = t.get_window_extent(fig.canvas.get_renderer()).height * 72 / fig.dpi
            ax.annotate(f" ({p:.0f}%)", (xi, n), xytext=(0, length_pt), textcoords="offset points",
                        rotation=90, ha="center", va="bottom", size=8, color="dimgrey")
    ax.set_xticks(np.arange(len(CATS)), [c.capitalize() for c in CATS])
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("Number of DMRs")
    ax.set_ylim(0, s.n_dmr.max() * 2.35)
    ax.grid(axis="x", visible=False)
    ps.fix_axes(ax, left=1.25)   # same frame height/position as the panel next to it on the overview page
    fig.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=False, fontsize=8, handlelength=0.7,
               handletextpad=0.3, columnspacing=0.4, borderaxespad=0.1)
    ps.save(fig, OUTDIR / f"dmr_region_bars_{tag}.png", OUTDIR / f"dmr_region_bars_{tag}.svg", tight=False)

print(summary[summary.direction == "all"].pivot(index="dataset", columns="region", values="percent")[CATS])
