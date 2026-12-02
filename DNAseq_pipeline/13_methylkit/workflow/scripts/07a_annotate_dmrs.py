"""Assign each methylKit DMR to promoter / exon / intron / intergenic.

Overlap (bp) of every DMR with each region type, on merged intervals (all genes pooled, both strands):
  promoter_bp, exon_bp, intron_bp (gene bodies minus exons), intergenic_bp (rest of the DMR)
Category (config dmr_assignment), order promoter > exon > intron > intergenic:
  "majority" (default) region type with the largest overlap; ties go to the first in the order
  "priority" first region type with >= 1 bp overlap (as genomation::annotateWithGeneParts)
Also lists the gene_ids whose promoter / gene body the DMR overlaps.
"""
from pathlib import Path

import numpy as np
import pandas as pd

REG = Path(snakemake.params.regions)  # noqa: F821
OUT = snakemake.output.tsv  # noqa: F821
MODE = snakemake.config.get("dmr_assignment", "majority")  # noqa: F821
if MODE not in ("majority", "priority"):
    raise ValueError(f"dmr_assignment must be 'priority' or 'majority', got {MODE!r}")
prom, gene, exon = (pd.read_csv(REG / f"{n}.bed", sep="\t", names=["chrom", "start", "end", "gene_id", "score",
                                                                   "strand"]) for n in ["promoters", "genes", "exons"])


def merge(df):
    """Merge intervals per chrom -> {chrom: (starts, ends, cumulative length before each interval)}."""
    out = {}
    for c, d in df.sort_values(["chrom", "start"]).groupby("chrom"):
        s, e = d.start.to_numpy(), d.end.to_numpy()
        idx = np.flatnonzero(np.r_[True, s[1:] > np.maximum.accumulate(e)[:-1]])
        ms, me = s[idx], np.maximum.reduceat(e, idx)
        out[c] = (ms, me, np.r_[0, np.cumsum(me - ms)[:-1]])
    return out


def coverage_upto(m, x):
    """Number of covered bp in [0, x) for merged intervals m."""
    s, e, cum = m
    i = np.searchsorted(s, x, side="right") - 1
    res = np.zeros_like(x)
    ok = i >= 0
    res[ok] = cum[i[ok]] + np.clip(np.minimum(x[ok], e[i[ok]]) - s[i[ok]], 0, None)
    return res


def overlap_bp(dmr, intervals):
    merged, out = merge(intervals), np.zeros(len(dmr), dtype=np.int64)
    for c, idx in dmr.groupby("chr").indices.items():
        if c in merged:   # methylKit tiles are 1-based closed -> 0-based half-open
            d = dmr.iloc[idx]
            out[idx] = coverage_upto(merged[c], d.end.to_numpy()) - coverage_upto(merged[c], d.start.to_numpy() - 1)
    return out


def overlapping_ids(dmr, df):
    """Comma-separated gene_ids of intervals in df overlapping each DMR."""
    res, maxlen = [""] * len(dmr), (df.end - df.start).max()
    by_chr = {c: d.sort_values("start") for c, d in df.groupby("chrom")}
    for k, (c, s, e) in enumerate(zip(dmr.chr, dmr.start - 1, dmr.end)):
        if (d := by_chr.get(c)) is not None:
            w = d.iloc[np.searchsorted(d.start.to_numpy(), s - maxlen):np.searchsorted(d.start.to_numpy(), e)]
            res[k] = ",".join(w.gene_id[(w.end > s)].unique())
    return res


dmr = pd.read_csv(snakemake.input.dmr, sep="\t")  # noqa: F821
dmr["chr"] = dmr["chr"].astype(str)
dmr["promoter_bp"] = overlap_bp(dmr, prom)
dmr["exon_bp"] = overlap_bp(dmr, exon)
dmr["intron_bp"] = overlap_bp(dmr, gene) - dmr.exon_bp
dmr["intergenic_bp"] = (dmr.end - dmr.start + 1).to_numpy() - overlap_bp(dmr, pd.concat([prom, gene]))
cats = np.array(["promoter", "exon", "intron", "intergenic"])
bp = dmr[[f"{c}_bp" for c in cats]].to_numpy()
dmr["region"] = cats[np.argmax(bp if MODE == "majority" else bp > 0, axis=1)]   # argmax: first maximum wins ties
dmr["direction"] = np.where(dmr["meth.diff"] > 0, "hyper", "hypo")
dmr["promoter_gene_ids"] = overlapping_ids(dmr, prom)
dmr["genebody_gene_ids"] = overlapping_ids(dmr, gene)
dmr["on_annotated_scaffold"] = dmr.chr.isin(gene.chrom.unique())
Path(OUT).parent.mkdir(parents=True, exist_ok=True)
dmr.to_csv(OUT, sep="\t", index=False)
print(Path(snakemake.input.dmr).name, dmr.region.value_counts().to_dict())  # noqa: F821
