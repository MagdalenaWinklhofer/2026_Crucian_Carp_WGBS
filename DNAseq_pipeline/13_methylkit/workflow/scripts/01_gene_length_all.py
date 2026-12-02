"""Gene length distribution of the C. carassius annotation (v5).

Outputs (<outdir>):
  gene_lengths.tsv                 one row per gene (span, longest transcript, mRNA and CDS length)
  gene_length_distribution.png/.svg

Gene length = genomic span of the gene row (end - start + 1), i.e. including introns and UTRs:
the region a DMR has to overlap to "hit" the gene.
Standalone: python 01_gene_length_all.py <gtf> <outdir>
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import plot_style as ps
from utils import read_gtf

GTF, OUTDIR = (snakemake.input.gtf, snakemake.params.outdir) if "snakemake" in globals() else sys.argv[1:3]  # noqa: F821
OUTDIR = Path(OUTDIR)
OUTDIR.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- per-gene lengths
gtf = read_gtf(GTF, transcript_id=True)
gtf["len"] = gtf.end - gtf.start + 1
genes = gtf[gtf.feature == "gene"]
tx = gtf[gtf.feature == "transcript"].set_index("transcript_id")
for feat, col in [("exon", "mrna_len"), ("CDS", "cds_len")]:
    tx[col] = gtf[gtf.feature == feat].groupby("transcript_id")["len"].sum().reindex(tx.index).fillna(0).astype(int)
longest = tx.sort_values("len", ascending=False).groupby("gene_id").head(1)
res = genes[["gene_id", "seqname", "start", "end", "strand", "len"]].rename(columns={"len": "gene_length"})
res["n_transcripts"] = tx.groupby("gene_id").size().reindex(res.gene_id, fill_value=0).values
res = res.merge(longest[["gene_id", "len", "mrna_len", "cds_len"]].rename(
    columns={"len": "longest_transcript_span", "mrna_len": "longest_transcript_mrna_len",
             "cds_len": "longest_transcript_cds_len"}), on="gene_id", how="left")
res.to_csv(OUTDIR / "gene_lengths.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- plot (4 x 4 cm): histogram of log10 gene length
ps.apply()
logL = np.log10(res.gene_length)
fig, ax = plt.subplots(figsize=ps.cm(4, 4.35))
ax.hist(logL, bins=40, density=True, color=ps.LIGHT, edgecolor="white", linewidth=0.2)
ax.axvline(np.median(logL), ymax=0.75, color="grey", ls=":", lw=0.8)   # stops below the median text
ax.text(0.5, 0.97, f"median {np.median(res.gene_length) / 1000:.1f} kb", ha="center", va="top", size=8,
        transform=ax.transAxes)
ax.set_xlim(2, 6)
ax.set_xticks([3, 5], ["1", "100"])   # log10(bp) -> kb
ax.set_yticks([0, 0.5])
ax.set_xlabel("Length (kb)")
ax.set_ylabel("Density")
ax.set_ylim(0, 0.9)   # room above the histogram for the text
# fixed margins (cm), same height and vertical margins as panels B and C of overview row 1, so the frames align
ps.fix_axes(ax, left=1.15, right=0.1, bottom=ps.ROW1_MARGIN_BOTTOM, top=ps.ROW1_MARGIN_TOP)
ps.save(fig, OUTDIR / "gene_length_distribution.png", OUTDIR / "gene_length_distribution.svg", tight=False)
