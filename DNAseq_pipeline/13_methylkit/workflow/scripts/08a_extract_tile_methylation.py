"""Per-sample CpG methylation of every DMR tile (all comparisons, both tile sizes).

Input: per-sample CpG bedGraphs of the cluster pipeline (cpg_bedgraph_dir/<sample>_mergedCpG.bedGraph, MethylDackel
mergeContext: both strands of a CpG merged; chr, start (0-based), end, %, methylated reads, unmethylated reads).
methylKit tiles lie on a fixed grid (start = k * size + 1, 1-based), so awk maps each CpG (1-based position =
start + 1) to its tile by arithmetic and looks it up in a hash. Separate rule so that changes to the pattern analysis
(08b) do not re-scan the bedGraphs.
CpGs with fewer than tile_min_cpg_coverage reads are skipped (as methRead(mincov = 3) in the methylKit tile scripts).
Tile methylation = 100 * methylated reads / all reads of its CpGs (coverage-weighted, as methylKit tiles).
Output: one row per sample x tile: tile_size, chr, start, sample, condition, n_cpg, coverage, mean_methylation (%).
"""
import tempfile
from pathlib import Path

import pandas as pd

import expression_utils as eu
from utils import scan_bedgraphs

OUT = snakemake.output.tsv  # noqa: F821
tiles = pd.concat([pd.read_csv(f, sep="\t", usecols=["chr", "start", "end"]) for f in snakemake.input.tsv])  # noqa: F821
tiles["size"] = tiles.end - tiles.start + 1
tiles = tiles[["size", "chr", "start"]].drop_duplicates()

# key = size SUBSEP chr SUBSEP tile start; number of CpGs, methylated and total reads per key
MIN_COV = int(snakemake.config.get("tile_min_cpg_coverage", 3))  # noqa: F821
AWK = """
BEGIN { FS = OFS = "\\t"; ns = split(SIZES, size, ",")
        while ((getline line < KEYS) > 0) { split(line, f, "\\t"); want[f[1] SUBSEP f[2] SUBSEP f[3]] = 1 } }
/^track/ { next }
{ cov = $5 + $6; if (cov < MINCOV) next
  pos = $2 + 1
  for (i = 1; i <= ns; i++) {
    k = size[i] SUBSEP $1 SUBSEP (int((pos - 1) / size[i]) * size[i] + 1)
    if (k in want) { n[k]++; m[k] += $5; c[k] += cov } } }
END { for (k in n) { split(k, f, SUBSEP); print f[1], f[2], f[3], n[k], m[k], c[k] } }
"""
with tempfile.NamedTemporaryFile("w", suffix=".tsv") as keys:
    tiles.to_csv(keys, sep="\t", header=False, index=False)
    keys.flush()
    sizes = ",".join(map(str, sorted(tiles["size"].unique())))
    raw, n_files = scan_bedgraphs(snakemake.config["cpg_bedgraph_dir"],  # noqa: F821
                                  ["-v", f"KEYS={keys.name}", "-v", f"SIZES={sizes}", "-v", f"MINCOV={MIN_COV}", AWK],
                                  ["tile_size", "chr", "start", "n_cpg", "meth", "coverage"], snakemake.threads)  # noqa: F821

agg = raw.astype({"tile_size": int, "start": int, "n_cpg": int, "meth": int, "coverage": int})
agg["condition"] = agg["sample"].str[0].map(eu.CONDITION)
agg["mean_methylation"] = (100 * agg.meth / agg.coverage).round(3)
agg = agg[["tile_size", "chr", "start", "sample", "condition", "n_cpg", "coverage", "mean_methylation"]]
Path(OUT).parent.mkdir(parents=True, exist_ok=True)
agg.sort_values(["tile_size", "chr", "start", "sample"]).to_csv(OUT, sep="\t", index=False)
print(f"{len(tiles)} tiles, {n_files} bedGraphs, {agg['sample'].nunique()} samples, "
      f"{agg.groupby(['tile_size', 'chr', 'start']).ngroups} tiles with CpGs")
