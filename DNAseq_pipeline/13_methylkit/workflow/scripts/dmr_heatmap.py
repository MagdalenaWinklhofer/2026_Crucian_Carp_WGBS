"""Clustered expression heatmap of DMR + DEG genes (as in notebook 8_match_dmr_to_expression.ipynb of the earlier workflow, but
TMM-normalised counts); used by 12_heatmap_whole_gene.py and 13_heatmap_promoter.py.

Genes: a DMR and DEG in the same comparison (DMR-DEG pair sheets of step 09a), pooled over the three comparisons.
  region="any"       DMR in the promoter, an exon or an intron; * = DMR in the promoter
  region="promoter"  DMR in the promoter only; extra row colour = methylation vs expression:
                     inverse = more methylation and less expression, or less methylation and more expression (upper
                     left / lower right in the scatter, panel K); same direction = more and more, or less and less
                     (upper right / lower left); mixed = the gene's promoter DMRs / comparisons disagree.
                     Colours: inverse dark brown, same direction light grey, mixed light tan.
Rows z-scored per gene, labelled with the SwissProt symbol; genes clustered, samples in the fixed order N, A, R
(eu.SAMPLE_ORDER, same in all heatmaps). Row colours: comparison (N to A has priority, as in the
notebook). Sample labels coloured by sex (black = male, red = female).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Patch

import expression_utils as eu
import plot_style as ps

QUADRANT = {"inverse": ("#6F4E37", "inverse: M\u2191 E\u2193 or M\u2193 E\u2191"),   # order = legend order
            "same direction": ("#D4D4D4", "same direction: M\u2191 E\u2191 or M\u2193 E\u2193"),
            "mixed": ("#D8C3A5", "mixed: promoter DMRs disagree")}
W, H_MAX = 16.0, 24.7   # A4 minus 2.5 cm margins (cm)


def make(xlsx, tile, region, cfg, out_png, out_svg, out_tsv):
    sheets = {k.split("_")[0]: d for k, d in pd.read_excel(xlsx, sheet_name=None).items() if k.endswith(f"_{tile}")}
    if region == "promoter":
        sheets = {c: d[d.relation_to_gene == "promoter"] for c, d in sheets.items()}
    genes = {c: set(d.gene_id) for c, d in sheets.items()}
    promoter = set().union(*(set(d.gene_id[d.relation_to_gene == "promoter"]) for d in sheets.values()))
    allg = sorted(set().union(*genes.values()))
    expr = eu.tmm_expression(cfg["expression"]["counts"], cfg["expression"]["min_total_counts"]).reindex(
        allg).dropna(how="all")

    COLS = ps.COMPARISON_COLORS
    row_col = {g: COLS[c] for c in ["RvsA", "RvsN", "AvsN"] for g in genes.get(c, set())}  # later wins: N to A
    rows = pd.DataFrame({"comparison": pd.Series(row_col)}).reindex(expr.index)
    names = eu.gene_names(cfg["functional_annotation"]["swissprot"], cfg["functional_annotation"]["kegg"])
    star = region == "any"
    labels = {g: eu.symbol(names, g) + ("*" if star and g in promoter else "") for g in expr.index}
    out = expr.copy()
    out.insert(0, "label", out.index.map(labels))
    out.insert(1, "comparisons", [", ".join(ps.COMPARISON_LABELS[c] for c in genes if g in genes[c]) for g in out.index])
    if region == "promoter":
        pairs = pd.concat(sheets.values())
        inv = (np.sign(pairs["meth.diff"]) != np.sign(pairs.log2FoldChange)).groupby(pairs.gene_id).agg(["all", "any"])
        quad = pd.Series(np.where(inv["all"], "inverse", np.where(inv["any"], "mixed", "same direction")),
                         index=inv.index)
        rows["meth. vs expr."] = quad.reindex(expr.index).map(lambda q: QUADRANT[q][0])
        out.insert(2, "methylation_vs_expression", quad.reindex(out.index))
    out.to_csv(out_tsv, sep="\t")

    ps.apply()
    female = sns.color_palette("hls", 8)[0]
    # fixed page size: 16 cm wide, rows 0.4 cm, at most 24.7 cm tall; legend below the heatmap
    H = min(H_MAX, 0.4 * len(expr) + 6.5)
    g = sns.clustermap(expr, cmap="vlag", z_score=0, figsize=ps.cm(W, H), cbar_pos=(0.9, 0.1, 0.02, 0.1),
                       cbar_kws={}, xticklabels=True, yticklabels=True, annot=True, fmt=".1f",
                       annot_kws={"fontsize": 6}, row_cluster=len(expr) > 1,
                       col_cluster=False,   # samples in the fixed order N, A, R (eu.SAMPLE_ORDER), as in 12b
                       dendrogram_ratio=(0.08, 0.05), colors_ratio=0.015, row_colors=rows)
    bottom_cm, right_cm = 4.6 if region == "promoter" else 4.2, 3.3
    g.gs.update(left=0.01, right=1 - right_cm / W, bottom=bottom_cm / H, top=1 - 0.15 / H)
    # colour bar in the right margin, right of "Protein symbol", centred on the heatmap
    hm = g.ax_heatmap.get_position()
    cb_h = min(3.5 / H, hm.height * 0.35)
    g.ax_cbar.set_position([1 - 0.95 / W, hm.y0 + (hm.height - cb_h) / 2, 0.25 / W, cb_h])
    g.ax_cbar.tick_params(labelsize=7, pad=1, length=2)
    g.ax_cbar.set_title("Gene\nexpression", fontsize=8, loc="center", pad=4)
    g.ax_heatmap.set_xlabel("Samples", fontsize=8, labelpad=2)
    g.ax_heatmap.set_ylabel("Protein symbol", fontsize=8)
    g.ax_heatmap.tick_params(axis="x", labelsize=8, pad=1)
    for lab in g.ax_heatmap.get_xticklabels():
        lab.set_color(female if eu.SEX.get(lab.get_text()) == "F" else "black")
    g.ax_heatmap.set_yticklabels([labels[t.get_text()] for t in g.ax_heatmap.get_yticklabels()], fontsize=8)
    g.ax_row_colors.tick_params(axis="x", labelsize=7, pad=1)
    leg = dict(frameon=False, fontsize=8, title_fontsize=8, handlelength=1, borderaxespad=0, alignment="left")
    y0 = (bottom_cm - 1.75) / H   # legends start right below the sample labels and strip names
    g.figure.legend([Patch(facecolor=COLS[c]) for c in COLS], [ps.COMPARISON_LONG[c].replace("\n", " ") for c in COLS],
                    title="Comparison", loc="upper left", bbox_to_anchor=(0.02, y0), **leg)
    g.figure.legend([Patch(facecolor="black"), Patch(facecolor=female)], ["male", "female"], title="Sample labels",
                    loc="upper left", bbox_to_anchor=(0.37, y0), **leg)
    if region == "promoter":
        present = set(out["methylation_vs_expression"].dropna())   # legend lists only categories that occur
        g.figure.legend([Patch(facecolor=col) for q, (col, _) in QUADRANT.items() if q in present],
                        [lab for q, (_, lab) in QUADRANT.items() if q in present],
                        title="Methylation vs Expression\n(M = promoter methylation, E = expression)", loc="upper left",
                        bbox_to_anchor=(0.58, y0), **leg)
    g.figure.text(0.02, 0.15 / H, "* DMR in the promoter" if star else
                  "all genes: DMR in the promoter (5 kb upstream)", ha="left", va="bottom", fontsize=7)
    Path(out_png).parent.mkdir(parents=True, exist_ok=True)
    g.figure.savefig(out_svg)   # exact page size (ClusterGrid.savefig would crop to the content)
    g.figure.savefig(out_png, dpi=ps.DPI)
    print(f"{tile} {region}: {len(expr)} genes in heatmap ({len(allg)} DMR+DEG genes)")
