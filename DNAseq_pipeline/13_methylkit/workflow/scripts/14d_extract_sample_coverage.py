"""Reads per CpG and sample inside the staircase target regions, from the per-sample CpG bedGraphs
(cpg_bedgraph_dir/<sample>_mergedCpG.bedGraph, MethylDackel mergeContext: chr, start (0-based), end, %, methylated
reads, unmethylated reads; strands merged). Drawn by 14e as the mean coverage per condition (coverage track), so
that the track shows the depth of a typical sample instead of the pooled sum.
Separate rule so that changes to the plot (14e) do not re-scan the ~12 GB of bedGraphs.
Output: one row per CpG and sample with >= 1 read: gene_id, start (1-based, as 14c), sample (24R2 -> R2), condition,
cov. A CpG missing from a sample's bedGraph has 0 reads there.
"""
import tempfile
from pathlib import Path

import pandas as pd

from utils import scan_bedgraphs

FLANK = int(snakemake.config.get("staircase_flank_bp", 0))  # noqa: F821
tg = pd.read_csv(snakemake.input.targets, sep="\t")  # noqa: F821
regions = tg.assign(lo=tg.region_start - FLANK, hi=tg.region_end + FLANK)[["chr", "lo", "hi", "gene_id"]]

# few regions: per chromosome a list of (lo, hi, gene); a CpG (1-based position = start + 1) is kept per region
AWK = """
BEGIN { FS = OFS = "\\t"
        while ((getline line < KEYS) > 0) { split(line, f, "\\t"); k = ++n[f[1]]
                                            lo[f[1], k] = f[2]; hi[f[1], k] = f[3]; gene[f[1], k] = f[4] } }
/^track/ { next }
($1 in n) { pos = $2 + 1
            for (k = 1; k <= n[$1]; k++)
              if (pos >= lo[$1, k] && pos <= hi[$1, k]) print gene[$1, k], pos, $5 + $6 }
"""
with tempfile.NamedTemporaryFile("w", suffix=".tsv") as keys:
    regions.to_csv(keys, sep="\t", header=False, index=False)
    keys.flush()
    raw, n_files = scan_bedgraphs(snakemake.config["cpg_bedgraph_dir"],  # noqa: F821
                                  ["-v", f"KEYS={keys.name}", AWK], ["gene_id", "start", "cov"],
                                  snakemake.threads)  # noqa: F821

out = raw.astype({"start": int, "cov": int})
out = out[out["cov"] > 0]
out["condition"] = out["sample"].str[0]
out = out[["gene_id", "start", "sample", "condition", "cov"]].sort_values(["gene_id", "start", "sample"])
Path(snakemake.output.tsv).parent.mkdir(parents=True, exist_ok=True)  # noqa: F821
out.to_csv(snakemake.output.tsv, sep="\t", index=False)  # noqa: F821
print(f"{n_files} bedGraphs, {out['sample'].nunique()} samples, {out.groupby(['gene_id', 'start']).ngroups} CpGs")
