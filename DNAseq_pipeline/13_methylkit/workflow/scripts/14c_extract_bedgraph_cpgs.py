"""All covered CpGs (significant or not) inside the staircase target regions, from the pooled per-condition
bedGraphs (data/<condition>_pooled_mergedCpG.bedGraph: chr, start (0-based), end, % methylated, methylated
reads, unmethylated reads; strands merged). Used as the faint background of the staircase plot (14d).

Methylation per condition = methylated / (methylated + unmethylated) reads, i.e. coverage-weighted over the
pooled samples; it can differ slightly from methylKit's meth.diff. A CpG is kept for a comparison only if both
conditions have >= staircase_min_coverage reads.
One row per CpG and comparison: gene_id, comparison (AvsN / RvsN / RvsA), chr, start (1-based, as in the
methylKit sites files), meth.diff (%, later minus earlier condition), pct1 / pct2 (% methylated in the earlier /
later condition; drawn by 14d), cov1, cov2.
"""
from pathlib import Path

import pandas as pd

FLANK = int(snakemake.config.get("staircase_flank_bp", 0))  # noqa: F821
MIN_COV = int(snakemake.config.get("staircase_min_coverage", 10))  # noqa: F821
COMPARISONS = {"AvsN": ("A", "N"), "RvsN": ("R", "N"), "RvsA": ("R", "A")}   # (later, earlier)
tg = pd.read_csv(snakemake.input.targets, sep="\t")  # noqa: F821


def read_condition(path):
    """Stream one ~1 GB bedGraph and keep only the CpGs inside a target region."""
    keep = []
    for chunk in pd.read_csv(path, sep="\t", header=None, skiprows=1, usecols=[0, 1, 4, 5],
                             names=["chr", "start0", "meth", "unmeth"], chunksize=5_000_000,
                             dtype={"chr": "category"}):
        for r in tg.itertuples():
            c = chunk[(chunk.chr == r.chr)
                      & (chunk.start0 + 1).between(r.region_start - FLANK, r.region_end + FLANK)]
            if len(c):
                keep.append(c.assign(gene_id=r.gene_id))
    cols = ["gene_id", "chr", "start", "pct", "cov"]
    if not keep:
        return pd.DataFrame(columns=cols)
    d = pd.concat(keep)
    d["chr"] = d["chr"].astype(str)
    d["start"] = d.start0 + 1
    d["cov"] = d.meth + d.unmeth
    d["pct"] = 100 * d.meth / d["cov"]
    return d[cols]


cond = {Path(f).name.split("_")[0]: read_condition(f) for f in snakemake.input.bedgraphs}  # noqa: F821
rows = []
for comp, (later, earlier) in COMPARISONS.items():
    m = cond[later].merge(cond[earlier], on=["gene_id", "chr", "start"], suffixes=("2", "1"))
    m = m[(m.cov1 >= MIN_COV) & (m.cov2 >= MIN_COV)]
    rows.append(m.assign(comparison=comp, **{"meth.diff": m.pct2 - m.pct1}))
out = pd.concat(rows)[["gene_id", "comparison", "chr", "start", "meth.diff", "pct1", "pct2", "cov1", "cov2"]]
Path(snakemake.output.tsv).parent.mkdir(parents=True, exist_ok=True)  # noqa: F821
out.sort_values(["gene_id", "start", "comparison"]).to_csv(snakemake.output.tsv, sep="\t", index=False)  # noqa: F821
print(out.groupby(["gene_id", "comparison"]).size().unstack(fill_value=0))
