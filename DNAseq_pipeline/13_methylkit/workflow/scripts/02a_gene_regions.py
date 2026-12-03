"""Define promoter, gene body, exon and intron regions from the GTF.

Promoter (upstream of the gene start, strand-aware; config: promoter):
  gene with a 5' UTR -> promoter.with_utr_bp, gene without -> promoter.without_utr_bp (both 5,000 bp at present)
Exons = union of the exons of all transcripts (incl. UTR exons); introns = gene body - exons (step 07).

Outputs: promoters.bed, genes.bed, exons.bed (0-based half-open, name = gene_id), gene_regions.tsv (one row per
gene), promoter_summary.tsv (genes and promoter lengths per rule; plotted by 02b_promoter_rules.py, panel B)
"""
from pathlib import Path

import numpy as np
import pandas as pd

from utils import read_gtf

OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
CFG = snakemake.config  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
pcfg = CFG["promoter"]
utr_feature = CFG.get("utr_feature", "five_prime_utr")

gtf = read_gtf(snakemake.input.gtf, features=["gene", "exon", utr_feature])  # noqa: F821
genes = pd.read_csv(snakemake.input.lengths, sep="\t")[  # noqa: F821
    ["gene_id", "seqname", "start", "end", "strand", "gene_length"]]
utr = gtf[gtf.feature == utr_feature]
genes["has_utr"] = genes.gene_id.isin(utr.gene_id)

# how often the most upstream 5' UTR does not start at the gene start (reported only)
g = genes.set_index("gene_id").join(utr.groupby("gene_id").agg(us=("start", "min"), ue=("end", "max")), how="inner")
utr_not_at_gene_start = int(((g.strand == "+") & (g.us != g.start)).sum() + ((g.strand == "-") & (g.ue != g.end)).sum())

prom_len = np.where(genes.has_utr, pcfg["with_utr_bp"], pcfg["without_utr_bp"])
genes["promoter_length"] = prom_len
genes["promoter_rule"] = np.where(genes.has_utr, f"5' UTR: {pcfg['with_utr_bp']} bp",
                                  f"no 5' UTR: {pcfg['without_utr_bp']} bp")
plus = genes.strand == "+"
# 1-based closed coordinates, clipped at position 1; empty if the gene starts at position 1
genes["promoter_start"] = np.where(plus, np.maximum(1, genes.start - prom_len), genes.end + 1)
genes["promoter_end"] = np.where(plus, genes.start - 1, genes.end + prom_len)
genes.loc[genes.promoter_end < genes.promoter_start, ["promoter_start", "promoter_end"]] = pd.NA
genes.to_csv(OUTDIR / "gene_regions.tsv", sep="\t", index=False)

exons = gtf[gtf.feature == "exon"].drop_duplicates(["seqname", "start", "end", "gene_id"])
for df, s, e, name in [(genes, "promoter_start", "promoter_end", "promoters"), (genes, "start", "end", "genes"),
                       (exons, "start", "end", "exons")]:
    df = df.dropna(subset=[s, e])
    pd.DataFrame({"chrom": df.seqname.astype(str), "start": df[s].astype(int) - 1, "end": df[e].astype(int),
                  "name": df.gene_id, "score": 0, "strand": df.strand}).sort_values(["chrom", "start"]).to_csv(
        OUTDIR / f"{name}.bed", sep="\t", header=False, index=False)

summary = (genes.groupby(["has_utr", "promoter_rule"])
           .agg(n_genes=("gene_id", "size"), median_promoter_bp=("promoter_length", "median"),
                min_promoter_bp=("promoter_length", "min"), max_promoter_bp=("promoter_length", "max"))
           .reset_index())
summary.to_csv(OUTDIR / "promoter_summary.tsv", sep="\t", index=False)
with open(OUTDIR / "promoter_summary.tsv", "a") as fh:
    fh.write(f"\n# UTR feature used: {utr_feature}\n"
             f"# genes with UTR whose most upstream UTR does not start at the gene start: {utr_not_at_gene_start}\n"
             f"# promoters clipped at scaffold start: {int((plus & (genes.start - prom_len < 1)).sum())}\n")

print(summary.to_string(index=False))
print(f"UTR not at gene start: {utr_not_at_gene_start}")
