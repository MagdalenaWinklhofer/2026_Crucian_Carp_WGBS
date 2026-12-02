"""Significant CpGs (methylKit sites files, data/<comparison>_p20_q05_sites.txt) inside the staircase target
regions (DMR tiles of step 14a +/- staircase_flank_bp). One row per CpG and comparison:
gene_id, comparison (AvsN / RvsN / RvsA), chr, start, strand, meth.diff (%), qvalue."""
from pathlib import Path

import pandas as pd

from utils import comp_of

FLANK = int(snakemake.config.get("staircase_flank_bp", 0))  # noqa: F821
tg = pd.read_csv(snakemake.input.targets, sep="\t")  # noqa: F821
sites = pd.concat([pd.read_csv(f, sep="\t").assign(comparison=comp_of(f)) for f in snakemake.input.sites])  # noqa: F821
out = pd.concat([sites[(sites.chr == r.chr) & sites.start.between(r.region_start - FLANK, r.region_end + FLANK)]
                 .assign(gene_id=r.gene_id) for r in tg.itertuples()] or [sites.assign(gene_id="")[:0]])
out = out[["gene_id", "comparison", "chr", "start", "strand", "meth.diff", "qvalue"]]
Path(snakemake.output.tsv).parent.mkdir(parents=True, exist_ok=True)  # noqa: F821
out.to_csv(snakemake.output.tsv, sep="\t", index=False)  # noqa: F821
print(out.groupby(["gene_id", "comparison"]).size().unstack(fill_value=0).reindex(tg.gene_id, fill_value=0))
