"""Significant CpGs + TMM expression for promoter DMR genes with inverse methylation/expression.

Left: methylation level (% methylated reads, pooled bedGraphs of each condition, from 14c) of every covered CpG
of the region, as three bars per CpG (Normoxia, Anoxia, Reoxygenation; same colours as the expression bars);
x = distance from the TSS in gene orientation (negative = upstream). Full colour = CpG significant (methylKit
sites file, from 14b) in the comparison named in the gene title; faint (alpha = staircase_nonsig_alpha) = not. DMR tiles: thin tracks above the
data, one row per tile size (light 300 bp, dark 1000 bp).
Right: TMM-normalised counts relative to the normoxia mean, Tukey HSD (** p <= 0.0455, *** p <= 0.0027).
Layout: one A4 page minus 2.5 cm margins (16 x 24.7 cm), genes in two columns; axis titles and legends shared.
"""
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.legend_handler import HandlerTuple

import expression_utils as eu
import plot_style as ps

OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
CFG = snakemake.config  # noqa: F821
FLANK = int(CFG.get("staircase_flank_bp", 0))
OUTDIR.mkdir(parents=True, exist_ok=True)
tg = pd.read_csv(snakemake.input.targets, sep="\t")  # noqa: F821
cpg = pd.read_csv(snakemake.input.cpg, sep="\t")  # noqa: F821
cpg_all = pd.read_csv(snakemake.input.cpg_all, sep="\t")  # noqa: F821
# % methylated per condition and CpG (a condition is kept if it passed the coverage filter in any comparison)
COND_OF = {"AvsN": ("N", "A"), "RvsN": ("N", "R"), "RvsA": ("A", "R")}   # (pct1, pct2) = (earlier, later)
level = pd.concat([cpg_all.assign(cond=cpg_all.comparison.map(lambda c, k=k: COND_OF[c][k]), pct=cpg_all[f"pct{k + 1}"])
                   for k in (0, 1)]).groupby(["gene_id", "start", "cond"]).pct.first().unstack()
level = level.reindex(columns=["N", "A", "R"])
# mean reads per sample, per condition and CpG (from 14d; a sample without the CpG counts as 0 reads; same CpGs as
# level, a condition only where its methylation is drawn)
scov = pd.read_csv(snakemake.input.sample_cov, sep="\t")  # noqa: F821
N_SAMPLES = scov.groupby("condition")["sample"].nunique()   # samples per condition (bedGraphs scanned)
covlev = (scov.groupby(["gene_id", "start", "condition"])["cov"].sum().unstack()
          .reindex(index=level.index, columns=["N", "A", "R"]).fillna(0) / N_SAMPLES.reindex(["N", "A", "R"]))
covlev = covlev.where(level.notna())
MIN_COV = int(CFG.get("staircase_min_coverage", 10))
MIN_COV_SAMPLE = MIN_COV / N_SAMPLES.max()   # the pooled drawing threshold, as mean reads per sample
NS_ALPHA = float(CFG.get("staircase_nonsig_alpha", 0.2))
tmm = eu.tmm_expression(CFG["expression"]["counts"], CFG["expression"]["min_total_counts"])
long = eu.relative_deviation(tmm, tg.gene_id.tolist())
post = eu.tukey(long)

ps.apply()
ORDER = ["Normoxia", "Anoxia", "Reoxygenation"]
CCOL = dict(zip(ORDER, sns.color_palette("Set2")))
TILE_COL = {"300bp": ps.LIGHT, "1000bp": ps.DARK}
SMALL = 6   # pt: tick labels, titles, notes inside the panels

# order: comparison (N to A, N to R, A to R), then hypermethylated before hypomethylated
COMP_ORDER = list(ps.COMPARISON_LABELS.values())
COMP_COLOR = {ps.COMPARISON_LABELS[c]: col for c, col in ps.COMPARISON_COLORS.items()}
tg["group_comp"] = tg.comparisons.str.split(",").str[0].str.strip()
tg = tg.assign(_c=tg.group_comp.map(COMP_ORDER.index), _m=(tg.methylation != "hyper").astype(int)).sort_values(
    ["_c", "_m", "symbol"], kind="stable").reset_index(drop=True)

COMP_CODE = {v: k for k, v in ps.COMPARISON_LABELS.items()}   # "N to A" -> "AvsN"

# one A4 page minus 2.5 cm margins (16 x 24.7 cm): genes in NCOL columns; per gene a stem plot (left) and a narrow
# expression bar plot (right). Every column has its own y titles (methylation left, expression right); x title,
# legends and notes at the bottom of the page.
NCOL = 2
n = max(len(tg), 1)
nrow = int(np.ceil(n / NCOL))
W, H_A4 = 16.0, 24.7   # A4 minus 2.5 cm margins (cm)
COV_CELL_H = 4.6       # coverage pages: fixed height per gene row (cm); the page is only as tall as needed
L, R, B, T_TOP = 1.15, 0.45, 2.1, 0.05      # page margins (cm): y titles, x title + legend + notes, top
GAP_X = 1.6                                 # between the gene columns: expression title + methylation title (cm)
CELL_W = (W - L - R - GAP_X * (NCOL - 1)) / NCOL
def draw(tracks, stem, coverage=False, genes=None, first=0, onepage=False):
    """One page; tracks=False: the three conditions side by side in one methylation panel per gene,
    tracks=True: one methylation track per condition; coverage=True: plus a short coverage track below
    (mean reads per sample).
    genes = the targets on this page (default all), first = index of the first panel letter.
    onepage=True (with coverage): all genes on one A4 page, rows squeezed to fit, no note text, legend in two
    right-aligned rows below the plots."""
    genes = tg if genes is None else genes
    n = max(len(genes), 1)
    nrow = int(np.ceil(n / NCOL))
    T = T_TOP + (0.25 if coverage else 0)   # coverage pages: room above row 1 for two-line titles
    if onepage:    # full A4 page; bottom: x title + two legend rows only
        B1 = 1.45
        CELL_H = (H_A4 - B1 - T) / nrow
        H = H_A4
    elif coverage:   # compact: fixed row height; 0.7 cm more at the bottom for the extra note lines
        CELL_H = COV_CELL_H
        H = T + nrow * CELL_H + B + 0.7
    else:          # full A4 page
        CELL_H = (H_A4 - B - T) / nrow
        H = H_A4
    fig = plt.figure(figsize=ps.cm(W, H))


    def box(x0, y0, w, h):
        """Axes rectangle in cm from the bottom left of the page."""
        return [x0 / W, y0 / H, w / W, h / H]


    title_h, strip_h, tick_h = 0.38, 0.12, 0.42
    stem_frac, bar_frac = 0.72, 0.20
    for i, r in enumerate(genes.itertuples()):
        col, row = i % NCOL, i // NCOL
        x0 = L + col * (CELL_W + GAP_X)
        y_top = H - T - row * CELL_H
        stem_w, bar_w = CELL_W * stem_frac, CELL_W * bar_frac
        lo, hi = r.region_start - FLANK, r.region_end + FLANK
        sign = 1 if r.strand == "+" else -1
        lo_d, hi_d = sorted([sign * (lo - r.tss), sign * (hi - r.tss)])
        tiles = []  # (tile size, start, end) in TSS coordinates
        for t in str(r.dmr_tiles).split(";"):
            size, coords = t.split(":")
            a, b = (int(x) for x in coords.split("-"))
            tiles.append((size, *sorted([sign * (a - r.tss), sign * (b - r.tss)])))
        sizes = sorted({t[0] for t in tiles}, key=lambda x: int(x[:-2]))
        plot_h = CELL_H - title_h - strip_h * len(sizes) - tick_h
        y_plot = y_top - title_h - strip_h * len(sizes) - plot_h
        trk = fig.add_axes(box(x0, y_plot + plot_h, stem_w, strip_h * len(sizes)))
        cov_h, gap_c = (plot_h * 0.2, 0.15) if coverage else (0, 0)   # coverage: extra information, kept short
        y_meth, meth_h = y_plot + cov_h + gap_c, plot_h - cov_h - gap_c
        if tracks:   # one track per condition, N on top, small gap between the tracks
            gap_t = 0.07
            th = (meth_h - 2 * gap_t) / 3
            axs = [fig.add_axes(box(x0, y_meth + (2 - k) * (th + gap_t), stem_w, th), sharex=trk) for k in range(3)]
        else:
            axs = [fig.add_axes(box(x0, y_meth, stem_w, meth_h), sharex=trk)]
        cax = fig.add_axes(box(x0, y_plot, stem_w, cov_h), sharex=trk) if coverage else None
        ax = cax if coverage else axs[-1]   # bottom axes carries the x ticks
        # DMR tile strip, one row per tile size; small gap so adjacent tiles stay distinguishable
        for k, size in enumerate(sizes):
            y0, colr = len(sizes) - 1 - k, TILE_COL.get(size, ps.MID)
            for _, a, b in [t for t in tiles if t[0] == size]:
                gap = 0.004 * (hi_d - lo_d)
                trk.plot([a + gap, b + 1 - gap], [y0, y0], lw=2.2, color=colr, solid_capstyle="butt")
        trk.set_ylim(-0.6, len(sizes) - 0.4)
        trk.axis("off")
        # title row: letter (far left), group bar in the comparison colour, gene name (bold) at the left edge of the
        # stem plot; comparison, direction and tile sizes right-aligned to the right edge of the stem plot
        y_title = y_top - title_h + 0.05
        fig.text((x0 - 0.95) / W, y_title / H, chr(65 + first + i), ha="left", va="bottom", fontsize=10, weight="bold")
        fig.patches.append(plt.Rectangle((x0 / W, (y_title + 0.02) / H), 0.07 / W, 0.26 / H, transform=fig.transFigure,
                                         color=COMP_COLOR.get(r.group_comp, "grey")))
        name = fig.text((x0 + 0.15) / W, y_title / H, r.symbol, ha="left", va="bottom", fontsize=SMALL + 1,
                        weight="bold")
        sizes_txt = " + ".join(re.findall(r"(\d+)bp", str(r.tile_sizes))) + " bp"   # "300 + 1000 bp"
        direction = f"{r.comparisons}: {r.methylation} / {r.expression}"
        info = fig.text((x0 + stem_w) / W, y_title / H, f"{direction}  ·  {sizes_txt}", ha="right", va="bottom",
                        fontsize=SMALL + 1)
        # long gene names: first a smaller info text, then on two lines (comparison / tile sizes), still right-aligned
        rend = fig.canvas.get_renderer()
        for step in (lambda: info.set_fontsize(SMALL),
                     lambda: (info.set_text(f"{direction}\n{sizes_txt}"), info.set_linespacing(1.0))):
            if name.get_window_extent(rend).x1 + 8 <= info.get_window_extent(rend).x0:
                break
            step()

        lv = level.loc[r.gene_id] if r.gene_id in level.index.get_level_values(0) else level.iloc[:0]
        sig = set(cpg.start[(cpg.gene_id == r.gene_id) & (cpg.comparison == COMP_CODE.get(r.group_comp))])
        is_sig = lv.index.isin(sig)
        off = 0.008 * (hi_d - lo_d)   # bar width; combined: the three conditions of one CpG stand side by side
        for k, (cond, full) in enumerate(zip(["N", "A", "R"], ORDER)):
            a_ = axs[k] if tracks else axs[0]
            dx, w_ = (0, off * 1.5) if tracks else ((k - 1) * off, off)
            for m, alpha, z in ((~is_sig, NS_ALPHA, 1), (is_sig, 1.0, 3)):   # faint first, behind
                c = lv[m][cond].dropna()
                x = sign * (c.index - r.tss) + dx
                a_.bar(x, c, width=w_, color=CCOL[full], alpha=alpha, lw=0, zorder=z)
        for a_ in axs:
            a_.axhline(0, color="grey", lw=0.5)
            if lo_d <= 0 <= hi_d:
                a_.axvline(0, color="grey", ls="--", lw=0.8)
            a_.set_ylim(-3, 103)
            a_.tick_params(labelsize=SMALL, pad=1, length=2)
        if not lo_d <= 0 <= hi_d:
            axs[0].text(0.99, 0.97, f"TSS {-hi_d:,} bp →" if hi_d < 0 else f"← TSS {lo_d:,} bp",
                        transform=axs[0].transAxes, ha="right", va="top", fontsize=SMALL, color="dimgrey", zorder=5)
        if tracks:
            for k, (cond, full) in enumerate(zip(["N", "A", "R"], ORDER)):
                axs[k].set_yticks([0, 100])
                axs[k].tick_params(axis="y", labelsize=SMALL - 1)
                lab0, lab100 = axs[k].get_yticklabels()   # keep both labels inside their own track
                lab0.set_va("bottom")
                lab100.set_va("top")
                if k < 2 or coverage:
                    axs[k].tick_params(labelbottom=False)
                axs[k].text(0.012, 0.93, cond, transform=axs[k].transAxes, ha="left", va="top", fontsize=SMALL,
                            weight="bold", color=CCOL[full], zorder=6,
                            bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.8))
        else:
            axs[0].set_yticks([0, 50, 100])
            if coverage:
                axs[0].tick_params(labelbottom=False)
        if coverage:   # mean reads per sample, per CpG and condition, side by side in the order N, A, R
            cv = covlev.loc[r.gene_id] if r.gene_id in covlev.index.get_level_values(0) else covlev.iloc[:0]
            for k, (cond, full) in enumerate(zip(["N", "A", "R"], ORDER)):
                c = cv[cond].dropna()
                cax.bar(sign * (c.index - r.tss) + (k - 1) * off, c, width=off, color=CCOL[full], lw=0, zorder=3)
            cax.axhline(MIN_COV_SAMPLE, color="dimgrey", ls=":", lw=0.6, zorder=4)
            cax.set_ylim(0, max(COV_MAX, 1) * 1.05)
            cax.yaxis.set_major_locator(plt.MaxNLocator(2))
            cax.tick_params(labelsize=SMALL - 1, pad=1, length=2)
            # two y titles per gene: methylation (%) next to the methylation panel, reads next to the coverage track
            for yc, txt in ((y_meth + meth_h / 2, "Methylation (%)"), (y_plot + cov_h / 2, "Reads")):
                fig.text((x0 - 0.62) / W, yc / H, txt, rotation=90, ha="center", va="center", fontsize=SMALL + 1)
        ax.set_xlim(lo_d, hi_d + 1)
        ax.xaxis.set_major_locator(plt.MaxNLocator(4))
        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}".replace(",", "\u2009")))

        # expression bars (N, A, R) with Tukey brackets
        bx = fig.add_axes(box(x0 + CELL_W - bar_w, y_plot, bar_w, plot_h + strip_h * len(sizes)))
        dd = long[long.Geneid == r.gene_id]
        if len(dd):
            kw = dict(data=dd, x="condition", y="rel_deviation", order=ORDER, hue="condition", hue_order=ORDER,
                      palette=CCOL, legend=False, ax=bx)
            sns.barplot(**kw, capsize=0.15, err_kws={"linewidth": 0.8}, width=0.75)
            sns.swarmplot(**kw, size=1.6, linewidth=0.3, edgecolor="k", alpha=0.6)
            top = dd.rel_deviation.max()
            y, h, step = top * 1.04, top * 0.02, top * 0.13
            k = 0
            for (c1, c2), p in post.get(r.gene_id, {}).items():
                if p <= 0.0455:
                    x1, x2 = ORDER.index(c1), ORDER.index(c2)
                    yy = y + k * step
                    bx.plot([x1, x1, x2, x2], [yy, yy + h, yy + h, yy], lw=0.5, c="k")
                    bx.text((x1 + x2) / 2, yy + h, eu.sig_cat(p), ha="center", va="bottom", fontsize=SMALL,
                            linespacing=0.5)
                    k += 1
            bx.set_ylim(0, max(1.5, (y + k * step) * 1.12))
        else:
            bx.text(0.5, 0.5, "< 50\ncounts", ha="center", va="center", transform=bx.transAxes, fontsize=SMALL)
        bx.set_xlabel("")
        bx.set_ylabel("")
        bx.set_xticks([0, 1, 2], ["N", "A", "R"])
        bx.tick_params(labelsize=SMALL, pad=1, length=2)
        bx.yaxis.set_major_locator(plt.MaxNLocator(3))
        bx.grid(axis="x", visible=False)

    # axis titles per column: methylation left of the stem plots, expression right of the bars, x title below
    rows_top, rows_bottom = H - T, H - T - nrow * CELL_H
    for col in range(min(NCOL, n)):
        x0 = L + col * (CELL_W + GAP_X)
        y_mid = (rows_top + rows_bottom) / 2 / H
        if not coverage:   # coverage pages: y titles per gene (methylation / reads)
            fig.text((x0 - 0.58) / W, y_mid, "Methylation (%)", rotation=90, ha="center", va="center", fontsize=8)
        fig.text((x0 + CELL_W + 0.3) / W, y_mid, "Expression relative to normoxia (TMM)", rotation=90, ha="center",
                 va="center", fontsize=8)
        fig.text((x0 + CELL_W * stem_frac / 2) / W, (rows_bottom - 0.08) / H, "Distance from TSS (bp)", ha="center",
                 va="top", fontsize=8)

    # legend and notes at the bottom of the page: four rows on the right, right-aligned (comparisons;
    # CpG significance; DMR tiles; conditions); the note fills the space to their left, top-aligned with row 1
    y_leg = rows_bottom - 0.5
    row = 0.37
    leg = dict(frameon=False, fontsize=7, borderaxespad=0, handletextpad=0.4, handlelength=1.2, columnspacing=1.0)
    comp_h = [plt.Line2D([], [], ls="", marker="|", markersize=8, markeredgewidth=2.5, color=c)
              for c in ps.COMPARISON_COLORS.values()]   # comparison colour = title bar only
    rows_leg = [(comp_h, COMP_ORDER, 0.8),
                ([plt.Rectangle((0, 0), 1, 1, color="dimgrey"),
                  plt.Rectangle((0, 0), 1, 1, color="dimgrey", alpha=NS_ALPHA)],
                 ["CpG significant in the title comparison", "not significant"], 1.2),
                ([plt.Line2D([], [], color=c, lw=2.2) for c in TILE_COL.values()], ["300 bp DMR tile", "1,000 bp DMR tile"],
                 1.2),
                ([plt.Rectangle((0, 0), 1, 1, color=CCOL[c]) for c in ORDER],
                 ["N = Normoxia", "A = Anoxia", "R = Reoxygenation"], 1.2)]
    if onepage:   # two rows: comparisons + CpG significance; DMR tiles + conditions
        rows_leg = [(rows_leg[0][0] + rows_leg[1][0], rows_leg[0][1] + rows_leg[1][1], 1.0),
                    (rows_leg[2][0] + rows_leg[3][0], rows_leg[2][1] + rows_leg[3][1], 1.2)]
    for k, (hs, labs, hl) in enumerate(rows_leg):   # every row ends at the right page margin
        fig.legend(hs, labs, loc="upper right", bbox_to_anchor=(1 - R / W, (y_leg - k * row) / H), ncol=len(hs),
                   handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)}, **{**leg, "handlelength": hl})
    if onepage:
        ps.save(fig, OUTDIR / f"{stem}.png", OUTDIR / f"{stem}.svg", tight=False)
        return
    fig.text(L / W, (y_leg + 0.02) / H,
             "Title: colour bar = comparison (see legend), gene name, comparison in which the promoter is\n"
             "differentially methylated: methylation direction / RNA expression in that comparison ·\n"
             "DMR tile window. Methylation: % methylated reads per CpG, samples pooled per\n"
             + ("condition; one track per condition (N, A, R), each 0-100 %.\n" if tracks else
                "condition; bars per CpG in the order N, A, R.\n") +
             (f"Reads: mean coverage per sample and CpG (n = {N_SAMPLES.max()} per condition; N, A, R\n"
              f"side by side); dotted line = {MIN_COV_SAMPLE:g} reads per sample (= {MIN_COV} pooled reads,\n"
              "needed for a CpG to be drawn).\n" if coverage else "") +
             "Tukey HSD ** p ≤ 0.0455, *** p ≤ 0.0027.",
             ha="left", va="top", fontsize=SMALL, color="dimgrey", linespacing=1.35)
    ps.save(fig, OUTDIR / f"{stem}.png", OUTDIR / f"{stem}.svg", tight=False)


COV_MAX = covlev.max().max() if len(covlev) else 1   # same coverage scale for all genes
draw(False, "staircase_tmm_inverse_promoter_genes")
draw(True, "staircase_tmm_inverse_promoter_genes_tracks")
half = int(np.ceil(len(tg) / 2))   # with coverage: two pages, 6 genes each; combined methylation panel
draw(False, "staircase_tmm_inverse_promoter_genes_tracks_coverage_p1", coverage=True, genes=tg.iloc[:half])
draw(False, "staircase_tmm_inverse_promoter_genes_tracks_coverage_p2", coverage=True, genes=tg.iloc[half:], first=half)
draw(False, "staircase_tmm_inverse_promoter_genes_coverage_onepage", coverage=True, onepage=True)   # all genes, A4

pd.DataFrame([{"gene_id": g, "comparison": f"{a} vs {b}", "tukey_p": p, "sig": eu.sig_cat(p)}
              for g, d in post.items() for (a, b), p in d.items()]).to_csv(
    OUTDIR / "tmm_tukey_inverse_promoter_genes.tsv", sep="\t", index=False)
print(f"{len(tg)} genes plotted")
