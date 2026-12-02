"""DMR -> gene listing as Excel (one sheet per methylKit file) and as <name>_dmr_gene_pairs.tsv.

One row per DMR-gene pair:
  region_dmr          category of the DMR as a whole (rule from config dmr_assignment)
  relation_to_gene    where the DMR sits relative to THIS gene (promoter / exon / intron), same rule
  *_bp_in_gene        bp of the DMR in this gene's promoter / exons / introns
Intergenic DMRs get one row with the nearest gene (by distance to gene body) instead.
"""
from pathlib import Path

import numpy as np
import pandas as pd

import plot_style as ps
from utils import comp_of, tile_of, write_xlsx

OUT = Path(snakemake.output.xlsx)  # noqa: F821
REG = Path(snakemake.params.regions)  # noqa: F821
MODE = snakemake.config.get("dmr_assignment", "majority")  # noqa: F821
PCFG = snakemake.config["promoter"]  # noqa: F821
# a gene is linked to a DMR if >= this fraction of the DMR lies in its promoter or gene body (0 = any overlap >= 1 bp)
MIN_FRAC = float(snakemake.config.get("gene_min_overlap_fraction", 0))  # noqa: F821
RULE_TEXT = {"majority": "Region type with the most bp of the DMR (ties: promoter > exon > intron > intergenic).",
             "priority": "First region type with >= 1 bp overlap: promoter > exon > intron > intergenic."}[MODE]
COLS = ["chr", "start", "end", "meth.diff", "direction", "pvalue", "qvalue", "region_dmr", "gene_id",
        "relation_to_gene", "promoter_bp_in_gene", "exon_bp_in_gene", "intron_bp_in_gene", "gene_start", "gene_end",
        "gene_strand", "gene_length", "has_5utr", "promoter_start", "promoter_end", "promoter_rule",
        "nearest_gene_id", "distance_to_nearest_gene_bp"]

genes = pd.read_csv(REG / "gene_regions.tsv", sep="\t").set_index("gene_id")
exons = pd.read_csv(REG / "exons.bed", sep="\t", names=["chrom", "start", "end", "gene_id", "score", "strand"])
exons_by_gene = {g: (d.start.to_numpy(), d.end.to_numpy()) for g, d in exons.groupby("gene_id")}
gene_by_chr = {c: d.sort_values("start") for c, d in genes.reset_index().groupby("seqname")}


def ov(s, e, a, b):
    return max(0, min(e, b) - max(s, a))


def union_overlap(s, e, starts, ends):
    """bp of [s, e) covered by the union of intervals (0-based half-open)."""
    a, b = np.clip(starts, s, e), np.clip(ends, s, e)
    iv = sorted(zip(a[b > a], b[b > a]))
    if not iv:
        return 0
    tot, cs, ce = 0, *iv[0]
    for x, y in iv[1:]:
        if x > ce:
            tot, cs, ce = tot + ce - cs, x, y
        else:
            ce = max(ce, y)
    return int(tot + ce - cs)


def promoter_body_bp(gi, s, e):
    """bp of [s, e) in the promoter and in the body of gene row gi."""
    p_bp = 0 if pd.isna(gi.promoter_start) else ov(s, e, int(gi.promoter_start) - 1, int(gi.promoter_end))
    return p_bp, ov(s, e, gi.start - 1, gi.end)


def nearest_gene(chrom, s, e):
    if (d := gene_by_chr.get(chrom)) is None:
        return "", np.nan
    gs, ge = d.start.to_numpy() - 1, d.end.to_numpy()
    dist = np.where(ge <= s, s - ge, np.where(gs >= e, gs - e, 0))
    i = int(np.argmin(dist))
    return d.gene_id.iloc[i], int(dist[i])


def ids(v):
    return set(filter(None, v.split(","))) if isinstance(v, str) else set()


def pairs(dmr):
    rows = []
    for r in dmr.itertuples(index=False):
        s, e = r.start - 1, r.end  # 0-based half-open
        linked = ids(r.promoter_gene_ids) | ids(r.genebody_gene_ids)
        if MIN_FRAC > 0:   # drop weak links: DMR mostly outside this gene's promoter + body
            linked = {g for g in linked if sum(promoter_body_bp(genes.loc[g], s, e)) >= MIN_FRAC * (e - s)}
        base = {"chr": r.chr, "start": r.start, "end": r.end, "meth.diff": r.meth_diff,
                "direction": r.direction, "pvalue": r.pvalue, "qvalue": r.qvalue, "region_dmr": r.region}
        if not linked:
            g, dist = nearest_gene(r.chr, s, e)
            rows.append({**base, "gene_id": "", "relation_to_gene": "intergenic",
                         "nearest_gene_id": g, "distance_to_nearest_gene_bp": dist})
        for g in sorted(linked):
            gi = genes.loc[g]
            p_bp, body_bp = promoter_body_bp(gi, s, e)
            ex_bp = union_overlap(s, e, *exons_by_gene[g]) if g in exons_by_gene and body_bp else 0
            bp = {"promoter": p_bp, "exon": ex_bp, "intron": body_bp - ex_bp}
            if MODE == "majority":   # largest overlap; max() keeps the first on ties -> promoter > exon > intron
                rel = max(bp, key=bp.get)
            else:
                rel = next((k for k, v in bp.items() if v), "intergenic")
            rows.append({**base, "gene_id": g, "relation_to_gene": rel, **{f"{k}_bp_in_gene": v for k, v in bp.items()},
                         "gene_start": gi.start, "gene_end": gi.end, "gene_strand": gi.strand,
                         "gene_length": gi.gene_length,
                         "has_5utr": bool(gi.has_utr), "promoter_start": gi.promoter_start,
                         "promoter_end": gi.promoter_end, "promoter_rule": gi.promoter_rule})
    return pd.DataFrame(rows).reindex(columns=COLS)


sheets, overview = {}, []
OUT.parent.mkdir(parents=True, exist_ok=True)
for f, n in zip(snakemake.input.tsv, snakemake.params.names):  # noqa: F821
    dmr = pd.read_csv(f, sep="\t").rename(columns={"meth.diff": "meth_diff"})
    sheet = f"{comp_of(n)}_{tile_of(n)}"[:31]
    t = sheets[sheet] = pairs(dmr)
    t.to_csv(OUT.parent / f"{n}_dmr_gene_pairs.tsv", sep="\t", index=False)
    overview.append({"sheet": sheet, "source_file": f"{n}_DMRs.txt",
                     "comparison": ps.COMPARISON_LABELS.get(comp_of(n), comp_of(n)), "n_DMRs": len(dmr),
                     "n_DMR_gene_rows": len(t), "n_genes_hit": t.gene_id.replace("", np.nan).nunique(),
                     **{f"DMRs_{c}": int((dmr.region == c).sum()) for c in ["promoter", "exon", "intron", "intergenic"]}})

readme = pd.DataFrame({"column": [
    "region_dmr", "relation_to_gene", "*_bp_in_gene", "promoter_rule",
    "nearest_gene_id / distance", "meth.diff / direction", "coordinates"], "meaning": [
    "Category of the DMR as a whole (as in the pie charts). " + RULE_TEXT,
    "Where the DMR lies relative to this gene; a DMR can be in the promoter of one gene and the intron of another.",
    "Overlap (bp) of the DMR with this gene's promoter, exons (all isoforms) and introns.",
    f"5'UTR: {PCFG['with_utr_bp']} bp; no 5'UTR: {PCFG['without_utr_bp']} bp; upstream of the gene start.",
    "Only for intergenic DMRs: closest gene body on the same scaffold and its distance in bp.",
    "methylKit difference (treatment - control, %); hyper > 0, hypo < 0. 'N to A' = AvsN file (A - N).",
    "1-based, closed (as in the methylKit and GTF files)."]})
write_xlsx(OUT, {"overview": pd.DataFrame(overview), "README": readme, **sheets})
print(pd.DataFrame(overview).to_string(index=False))
