"""Methylation patterns across the three comparisons, per DMR tile and per gene, with a replicate check.

Tile level: a tile is a DMR in 1-3 comparisons; meth.diff gives the direction (+ hyper, - hypo) in
N to A (A - N), N to R (R - N) and A to R (R - A). Patterns:
  transient     N to A, reversed in A to R (opposite sign), not in N to R
  persistent    N to A and N to R in the same direction, not in A to R
  late          N to R and A to R in the same direction, not in N to A (arises after reoxygenation)
  progressive   N to A and A to R in the same direction (N to R not significant or the same direction)
  N to A only / N to R only / A to R only, other (any other combination)
Gene level: patterns of the DMR tiles linked to the gene (step 03 pairs); main_pattern = most frequent tile
pattern, "mixed" on a tie.

Replicate check: the comparisons share sample groups, so one unusual sample in a shared group can create a
two-comparison pattern on its own. The shared group is tested: transient -> A (vs N + R), persistent -> N
(vs A + R), late -> R (vs N + A). Per tile, from the per-sample tile methylation (08a):
  effect                      direction-signed difference shared-group mean - reference mean (%)
  n_replicates_consistent     replicates of the shared group on the expected side of the reference mean
  all_replicates_consistent   all of them are
  effect_without_most_extreme effect after dropping the shared-group replicate furthest in the expected direction
  one_sample_driven           effect_without_most_extreme < half of effect
Outputs (results/08_dmr_patterns_upset/): tile_patterns_<tiles>.tsv (used by the UpSet plot, step 08),
replicate_check_<tiles>.tsv, gene_patterns_<tiles>.tsv, pattern_summary.tsv.
"""
from pathlib import Path

import numpy as np
import pandas as pd

from utils import comp_of, tile_of

OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
DIFF = {"AvsN": "diff_N_to_A", "RvsN": "diff_N_to_R", "RvsA": "diff_A_to_R"}   # N to A, N to R, A to R
PATTERNS = {"transient": "N to A, reversed A to R", "persistent": "N to A and N to R", "late": "N to R and A to R",
            "progressive": "N to A, A to R same sign", "N to A only": "", "N to R only": "", "A to R only": "",
            "other": "other combinations"}   # name: description (figure label, README)
SHARED = {"transient": ("A", ["N", "R"], "AvsN", 1),     # shared group, reference groups, comparison, sign
          "persistent": ("N", ["A", "R"], "AvsN", -1),   # N differs from A and R: opposite of the N to A change
          "late": ("R", ["N", "A"], "RvsN", 1)}


def classify(na, nr, ar):
    """Signs (-1, 0, 1) of N to A, N to R, A to R -> pattern."""
    if na and ar and na == -ar and not nr:
        return "transient"
    if na and nr and na == nr and not ar:
        return "persistent"
    if nr and ar and nr == ar and not na:
        return "late"
    if na and ar and na == ar and nr in (0, na):
        return "progressive"
    return {(1, 0, 0): "N to A only", (0, 1, 0): "N to R only", (0, 0, 1): "A to R only"}.get(
        (bool(na), bool(nr), bool(ar)), "other")


meth = pd.read_csv(snakemake.input.meth, sep="\t")  # noqa: F821
summary_rows = []
for tile in snakemake.params.tiles:  # noqa: F821
    size = int(tile[:-2])
    # ------------------------------------------------------------ tile patterns
    t = pd.DataFrame({comp_of(f): pd.read_csv(f, sep="\t", usecols=["chr", "start", "meth.diff"])
                     .set_index(["chr", "start"])["meth.diff"]
                      for f in snakemake.input.annotated if tile_of(f) == tile and comp_of(f) in DIFF}  # noqa: F821
                     ).reindex(columns=list(DIFF))
    t["pattern"] = [classify(*row) for row in np.sign(t.fillna(0)).astype(int).itertuples(index=False)]
    t = t.rename(columns=DIFF).reset_index()

    # ------------------------------------------------------------ replicate check of the shared group
    wide = meth[meth.tile_size == size].pivot_table(index=["chr", "start"], columns="sample",
                                                    values="mean_methylation")
    checks = []
    for pat, (grp, ref, comp, sgn) in SHARED.items():
        for r in t[t.pattern == pat].itertuples(index=False):
            if (r.chr, r.start) not in wide.index:
                continue
            vals = wide.loc[(r.chr, r.start)]
            g = vals[[s for s in vals.index if s[0] == grp]].dropna()
            rv = vals[[s for s in vals.index if s[0] in ref]].dropna()
            if len(g) < 2 or len(rv) < 2:
                continue
            d = sgn * np.sign(getattr(r, DIFF[comp]))   # expected direction of the shared group vs the others
            dev = d * (g - rv.mean())                    # > 0 = replicate on the expected side
            effect, without = dev.mean(), dev.drop(dev.idxmax()).mean()
            checks.append({"chr": r.chr, "start": r.start, "pattern": pat, "shared_group": grp,
                           "n_replicates": len(g), "n_replicates_consistent": int((dev > 0).sum()),
                           "all_replicates_consistent": bool((dev > 0).all()),
                           "effect": round(effect, 2), "effect_without_most_extreme": round(without, 2),
                           "one_sample_driven": bool(without < 0.5 * effect),
                           **{f"meth_{s}": round(v, 1) for s, v in vals.items() if pd.notna(v)}})
    chk = pd.DataFrame(checks)
    if len(chk):
        t = t.merge(chk[["chr", "start", "all_replicates_consistent", "one_sample_driven"]], how="left")
    t.to_csv(OUTDIR / f"tile_patterns_{tile}.tsv", sep="\t", index=False)
    chk.to_csv(OUTDIR / f"replicate_check_{tile}.tsv", sep="\t", index=False)

    # ------------------------------------------------------------ gene patterns
    links = pd.concat([p[p.gene_id.notna() & (p.gene_id != "")] for p in
                       (pd.read_csv(f, sep="\t", usecols=["chr", "start", "gene_id"])
                        for f in snakemake.input.pairs if tile_of(f) == tile)])  # noqa: F821
    links = links.drop_duplicates().merge(t[["chr", "start", "pattern"]], on=["chr", "start"])
    counts = links.groupby(["gene_id", "pattern"]).size().unstack(fill_value=0).reindex(
        columns=list(PATTERNS), fill_value=0)
    genes = counts.add_prefix("n_tiles_")
    genes.insert(0, "main_pattern", np.where(counts.eq(counts.max(axis=1), axis=0).sum(axis=1) > 1, "mixed",
                                             counts.idxmax(axis=1)))
    genes.reset_index().to_csv(OUTDIR / f"gene_patterns_{tile}.tsv", sep="\t", index=False)

    for pat in PATTERNS:
        c = chk[chk.pattern == pat] if len(chk) else chk
        checked = pat in SHARED
        summary_rows.append({
            "tiles": tile, "pattern": pat, "description": PATTERNS[pat], "n_tiles": int((t.pattern == pat).sum()),
            "n_genes_main_pattern": int((genes.main_pattern == pat).sum()),
            "n_tiles_checked": len(c) if checked else None,
            "n_all_replicates_consistent": int(c.all_replicates_consistent.sum()) if checked else None,
            "n_one_sample_driven": int(c.one_sample_driven.sum()) if checked else None})
    summary_rows.append({"tiles": tile, "pattern": "mixed", "description": "gene with several patterns, tie",
                         "n_tiles": None, "n_genes_main_pattern": int((genes.main_pattern == "mixed").sum())})

summary = pd.DataFrame(summary_rows)
summary.to_csv(OUTDIR / "pattern_summary.tsv", sep="\t", index=False)
print(summary.to_string(index=False))
