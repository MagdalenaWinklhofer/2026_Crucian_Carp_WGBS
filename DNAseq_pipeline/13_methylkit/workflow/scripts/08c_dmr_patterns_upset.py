"""Panel H of the overview page: UpSet plot of the DMR tiles per combination of comparisons, from the tile patterns
of step 08 (tile_patterns_<tiles>.tsv). Bars = DMR tiles per combination; dots below = which comparisons.
Two-comparison bars (pattern, shared group in brackets) are split by the replicate check of step 08.
  -> results/08_dmr_patterns_upset/dmr_patterns_upset_<tiles>.png/.svg
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import plot_style as ps

tile = snakemake.wildcards.tiles  # noqa: F821
size = int(tile[:-2])
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
DIFF = {"AvsN": "diff_N_to_A", "RvsN": "diff_N_to_R", "RvsA": "diff_A_to_R"}   # as in step 08
SHARED_GROUP = {"transient": "A", "persistent": "N", "late": "R"}
t = pd.read_csv(snakemake.input.patterns, sep="\t")  # noqa: F821
if "all_replicates_consistent" not in t:
    t["all_replicates_consistent"] = pd.NA

# ------------------------------------------------------------ figure: UpSet plot of DMR tiles
# bars = DMR tiles per combination of comparisons; dots below = which comparisons. Two-comparison bars (the
# shared group in brackets) are split: dark = all 4 replicates of the shared group on the expected side,
# light = 3 or fewer, pale = directions that do not fit the pattern. Other bars are grey (no replicate check).
mem = t[list(DIFF.values())].notna().to_numpy()
combos = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 0), (0, 1, 1), (1, 1, 1)]
pair_pattern = {(1, 0, 1): "transient", (1, 1, 0): "persistent", (0, 1, 1): "late"}
bars, names = [], []   # per combo: agree, rest, odd, unchecked
for cb in combos:
    sub = t[(mem == np.array(cb, bool)).all(axis=1)]
    if pat := pair_pattern.get(cb):
        p = sub[sub.pattern == pat]
        k = int(p["all_replicates_consistent"].astype("boolean").fillna(False).sum())
        bars.append((k, len(p) - k, len(sub) - len(p), 0))
        names.append(f"{pat} ({SHARED_GROUP[pat]})")
    else:
        bars.append((0, 0, 0, len(sub)))
        names.append(None)
agree, rest, odd, unchecked = map(np.array, zip(*bars))
tot = agree + rest + odd + unchecked

ps.apply(panel=True)
# fixed layout (cm): the bar frame has the same top margin and height as the DMR region bars next to it on
# the overview page (ps.fix_axes margins of a 4 cm panel), the dot matrix directly below it
W, H, LEFT, RIGHT, MATRIX_H, GAP = 8.45, 4.45, 1.7, 0.1, 0.95, 0.05
frame_h = 4 - ps.ROW_MARGIN_BOTTOM - ps.ROW_MARGIN_TOP
bar_bottom = H - ps.ROW_MARGIN_TOP - frame_h
fig = plt.figure(figsize=ps.cm(W, H))
ax = fig.add_axes([LEFT / W, bar_bottom / H, (W - LEFT - RIGHT) / W, frame_h / H])
axm = fig.add_axes([LEFT / W, (bar_bottom - GAP - MATRIX_H) / H, (W - LEFT - RIGHT) / W, MATRIX_H / H])
x = np.arange(len(combos))
ax.bar(x, unchecked, color="#BDBDBD", width=0.6, label="not checked")
ax.bar(x, agree, color=ps.MID, width=0.6, label="all 4 replicates same direction")   # DMR region bar colours
ax.bar(x, rest, bottom=agree, color=ps.LIGHT, width=0.6, label="≤ 3 of 4 replicates")
ax.bar(x, odd, bottom=agree + rest, color=ps.PALE, width=0.6, label="direction does not fit")
for xi, n in zip(x, tot):
    ax.text(xi, n, f"{n:,}", ha="center", va="bottom", size=8)
# pattern name + shared group above the bar count; "persistent" one level higher so neighbours cannot touch
for xi, n, name in zip(x, tot, names):
    if name:
        ax.annotate(name.replace(" (", "\n("), (xi, n), xytext=(0, 30 if name.startswith("persistent") else 10),
                    textcoords="offset points", ha="center", va="bottom", size=8, color="dimgrey",
                    linespacing=0.9)
ax.set_xticks([])
ax.set_xlim(-0.6, len(combos) - 0.4)
ax.set_ylim(0, tot.max() * 1.3)
ax.set_ylabel(f"DMR tiles\n({size:,} bp windows)")
ax.grid(axis="x", visible=False)
fig.legend(loc="upper center", bbox_to_anchor=(0.55, 1.0), borderaxespad=0.1, ncol=2, frameon=False, fontsize=8,
           handlelength=0.7, handletextpad=0.3, columnspacing=0.8, labelspacing=0.2)
for yi in range(3):
    axm.scatter(x, [yi] * len(x), s=14, color="#DDDDDD", zorder=1)
for xi, cb in zip(x, combos):
    ys = [i for i, v in enumerate(cb) if v]
    axm.plot([xi] * len(ys), ys, color="black", lw=0.8, zorder=2)
    axm.scatter([xi] * len(ys), ys, s=14, color="black", zorder=3)
axm.set_yticks(range(3), ["N to A", "N to R", "A to R"])
axm.set_ylim(2.5, -0.5)
axm.set_xlim(ax.get_xlim())
axm.set_xticks([])
axm.tick_params(axis="y", length=0)
axm.grid(False)
for sp in axm.spines.values():
    sp.set_visible(False)
ps.save(fig, OUTDIR / f"dmr_patterns_upset_{tile}.png", OUTDIR / f"dmr_patterns_upset_{tile}.svg", tight=False)

