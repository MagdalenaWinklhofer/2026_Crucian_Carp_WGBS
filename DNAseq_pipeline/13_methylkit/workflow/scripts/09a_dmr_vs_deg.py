"""Compare genes with methylKit DMRs to DEGs (RNAseq_pipeline/11_identify_DEG).

DEG as in 11_identify_DEG.ipynb: padj <= 0.05 and |log2FC| >= log2(1.3), NA rows dropped.
comp_anoxia_reoxygenation.csv holds log2(R/A) (correlation with log2(A/N) - log2(R/N) is -0.999), so for every
comparison positive = higher in the later condition, as methylKit meth.diff (AvsN = A - N, RvsN = R - N, RvsA = R - A).
Gene sets per comparison and tile size: any DMR (promoter, exon or intron) / promoter DMR; one-sided Fisher's exact
test for enrichment against all genes tested by DESeq2 (padj not NA).

Outputs (results/09_venn_dmr_vs_deg/):
  dmr_vs_deg.xlsx          overview + one sheet per dataset with all DMR-DEG gene pairs (used by 11, 16, 18)
  dmr_vs_deg_summary.tsv   overview table
The Venn (09) and the scatter (11) are separate steps.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

import plot_style as ps
from utils import comp_of, load_degs, tile_of, write_xlsx

NAMES = list(snakemake.params.names)  # noqa: F821
OUTDIR = Path(snakemake.params.outdir)  # noqa: F821
CFG = snakemake.config["deg"]  # noqa: F821
OUTDIR.mkdir(parents=True, exist_ok=True)
deg_tables = load_degs(CFG)
for comp, d in deg_tables.items():
    print(comp, "tested:", len(d), "DEGs:", int(d.is_DEG.sum()))

rows, sheets = [], {}
for f, n in zip(snakemake.input.pairs, NAMES):  # noqa: F821
    comp, tile = comp_of(n), tile_of(n)
    pairs = pd.read_csv(f, sep="\t")
    pairs = pairs[pairs.gene_id.notna() & (pairs.gene_id != "")]
    deg = deg_tables[comp]
    universe, degs = set(deg.index), set(deg.index[deg.is_DEG])
    for kind, genes in {"any": set(pairs.gene_id),
                        "promoter": set(pairs.gene_id[pairs.relation_to_gene == "promoter"])}.items():
        g_u = genes & universe
        a, b, c = len(g_u & degs), len(g_u - degs), len(degs - g_u)
        odds, p = fisher_exact([[a, b], [c, len(universe) - a - b - c]], alternative="greater")
        rows.append({"dataset": n, "comparison": ps.COMPARISON_LABELS[comp], "tiles": tile,
                     "dmr_location": "promoter, exon or intron" if kind == "any" else "promoter",
                     "genes_with_DMR": len(genes), "genes_with_DMR_tested_in_DESeq2": len(g_u),
                     "DEGs": len(degs), "overlap": a, "expected_overlap": round(len(g_u) * len(degs) / len(universe), 1),
                     "odds_ratio": round(odds, 2), "fisher_p_enrichment": p,
                     "overlap_gene_ids": ", ".join(sorted(g_u & degs))})

    m = pairs.merge(deg[deg.is_DEG][["baseMean", "log2FoldChange", "padj", "regulation"]],
                    left_on="gene_id", right_index=True, how="inner")
    m["methylation_vs_expression"] = np.where((m.direction == "hyper") == (m.regulation == "down"),
                                              "inverse (hyper-down / hypo-up)", "same direction (hyper-up / hypo-down)")
    order = {"promoter": 0, "exon": 1, "intron": 2}
    m = m.sort_values(["relation_to_gene", "padj"], key=lambda s: s.map(order) if s.name == "relation_to_gene" else s)
    sheets[f"{comp}_{tile}"] = m[["gene_id", "relation_to_gene", "region_dmr", "chr", "start", "end", "meth.diff",
                                  "direction", "qvalue", "log2FoldChange", "padj", "baseMean", "regulation",
                                  "methylation_vs_expression", "promoter_bp_in_gene", "exon_bp_in_gene",
                                  "intron_bp_in_gene", "gene_start", "gene_end", "gene_strand", "gene_length",
                                  "has_5utr", "promoter_rule"]]

summary = pd.DataFrame(rows)
summary.to_csv(OUTDIR / "dmr_vs_deg_summary.tsv", sep="\t", index=False)
readme = pd.DataFrame({"item": [
    "DEG", "Direction", "genes_with_DMR", "overlap / expected_overlap", "fisher_p_enrichment",
    "relation_to_gene", "methylation_vs_expression"], "meaning": [
    f"padj <= {CFG['padj_threshold']} and |log2FC| >= log2({CFG['fold_threshold']}) from "
    "RNAseq_pipeline/11_identify_DEG/comp_*.csv",
    "log2FC and meth.diff both positive = higher in the later condition (A in N to A, R in N to R and A to R).",
    "'promoter, exon or intron' = any gene-associated DMR; 'promoter' = DMR in the promoter of that gene.",
    "observed number of genes with DMR that are DEG vs. expected by chance (genes tested in DESeq2 as background).",
    "one-sided Fisher's exact test for enrichment of DEGs among genes with DMRs.",
    "where the DMR lies relative to this gene (promoter > exon > intron).",
    "inverse = hypermethylated & downregulated or hypomethylated & upregulated (classic promoter repression)."]})
write_xlsx(OUTDIR / "dmr_vs_deg.xlsx",
           {"overview": summary, "README": readme, **{k[:31]: t for k, t in sorted(sheets.items())}})

print(summary.drop(columns="overlap_gene_ids").to_string(index=False))
