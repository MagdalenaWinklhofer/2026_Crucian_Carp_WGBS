"""Annotate all genes that have a methylKit DMR and are DEG (focus: DMR in the promoter).

Sources (config functional_annotation): SwissProt best blastp hit, KEGG KO, GO terms via SwissProt,
InterProScan domains of the v5 annotation.
Outputs (results/14_staircase/):
  promoter_dmr_deg_genes.xlsx   promoter_genes (one row per gene), promoter_details (per DMR),
                                all_dmr_deg_genes (any region), README
  staircase_targets.tsv         promoter DMR + DEG genes with inverse methylation/expression (for the staircase, step 14)
"""
import pandas as pd

import expression_utils as eu
import plot_style as ps
from utils import tile_sorted, write_xlsx

A = snakemake.config["functional_annotation"]  # noqa: F821
sheets = pd.read_excel(snakemake.input.xlsx, sheet_name=None)  # noqa: F821
pairs = pd.concat([d.assign(dataset=k) for k, d in sheets.items() if k not in ("overview", "README")],
                  ignore_index=True)
pairs["comparison"] = pairs.dataset.str.split("_").str[0].map(ps.COMPARISON_LABELS)
pairs["tiles"] = pairs.dataset.str.split("_").str[1]


def joined(s):
    return ", ".join(sorted(set(s)))


# ---------------------------------------------------------------- annotation sources
genes = sorted(pairs.gene_id.unique())
names = eu.gene_names(A["swissprot"])
ko = eu.kegg_table(A["kegg"])
go = pd.read_csv(A["go"], sep="\t", dtype=str)
go["GO_id"] = go.GO_id.str.strip()
terms = pd.read_csv(A["go_terms"], sep="\t", dtype=str)
terms["id"] = terms["id"].str.strip()
go = go[go.gene_id.isin(genes)].merge(terms, left_on="GO_id", right_on="id", how="left")
ipr = pd.read_csv(A["interpro"], sep="\t", header=None, usecols=range(13), dtype=str, names=[
    "tx", "md5", "len", "db", "acc", "desc", "s", "e", "score", "status", "date", "ipr", "ipr_desc"])
ipr["gene_id"] = ipr.tx.str.replace(r"\.t\d+.*$", "", regex=True)
ipr = ipr[ipr.gene_id.isin(genes)]


def domains(g):
    """InterPro entries; member-database descriptions (Pfam, PANTHER, ...) if there is no InterPro entry."""
    d = ipr[ipr.gene_id == g]
    a = set(d.loc[d.ipr_desc.notna() & (d.ipr_desc != "-"), "ipr_desc"]) or \
        set(d.loc[d.desc.notna() & (d.desc != "-"), "desc"])
    return "; ".join(sorted(a))


annot = pd.DataFrame({"gene_id": genes})
annot["symbol"] = annot.gene_id.map(names.symbol)
annot["uniprot_best_hit"] = annot.gene_id.map(names.uniprot_id)
annot["swissprot_product"] = annot.gene_id.map(names["product"])
annot["kegg_ko"] = annot.gene_id.map(ko.ko_id)
annot["kegg_definition"] = annot.gene_id.map(ko.ko_definition)
annot["symbol"] = annot.symbol.fillna(annot.kegg_definition.str.split(";").str[0].str.split(",").str[0])
for ns, col in [("BP", "biological_process"), ("MF", "molecular_function"), ("CC", "cellular_component")]:
    d = go[go.namespace == ns]
    annot[f"GO_{col}"] = annot.gene_id.map(lambda g: "; ".join(sorted(set(d[d.gene_id == g].name.dropna()))))
annot["interpro_domains"] = annot.gene_id.map(domains)
annot = annot.set_index("gene_id")


# ---------------------------------------------------------------- tables
def per_gene(d):
    r, dmrs = d.iloc[0], d.drop_duplicates(["chr", "start", "end"])
    return pd.Series({
        "comparisons": joined(d.comparison),
        "tile_sizes": ", ".join(tile_sorted(set(d.tiles))),
        "n_DMRs": len(dmrs),
        "DMR_regions": "; ".join(f"{c}:{s}-{e} ({m:+.1f}%)" for c, s, e, m in
                                 dmrs[["chr", "start", "end", "meth.diff"]].itertuples(index=False)),
        "methylation": joined(d.direction),
        "log2FoldChange": ", ".join(f"{x:.2f}" for x in sorted(set(d.log2FoldChange.round(3)))),
        "padj": d.padj.min(),
        "expression": joined(d.regulation),
        "methylation_vs_expression": joined(d.methylation_vs_expression),
        "gene_length": r.gene_length, "promoter_rule": r.promoter_rule,
        "gene_location": f"{r.chr}:{int(r.gene_start)}-{int(r.gene_end)} ({r.gene_strand})",
    })


def gene_table(d, lead):
    t = d.groupby("gene_id").apply(per_gene, include_groups=False).join(annot).reset_index()
    t["DMR_in_promoter"] = t.gene_id.isin(prom.gene_id)
    return t[lead + [c for c in t.columns if c not in lead + ["DMR_in_promoter"]]]


prom = pairs[pairs.relation_to_gene == "promoter"]
prom_genes = gene_table(prom, ["gene_id", "symbol", "swissprot_product", "kegg_definition",
                               "methylation_vs_expression", "comparisons"]
                        ).sort_values(["methylation_vs_expression", "padj"])
all_genes = gene_table(pairs, ["gene_id", "symbol", "DMR_in_promoter"]
                       ).sort_values(["DMR_in_promoter", "padj"], ascending=[False, True])
details = prom.merge(annot[["symbol", "swissprot_product"]], left_on="gene_id", right_index=True, how="left")
readme = pd.DataFrame({"item": ["promoter_genes", "promoter_details", "all_dmr_deg_genes", "symbol",
                                "GO terms", "interpro_domains", "methylation_vs_expression"], "meaning": [
    "genes with a methylKit DMR in their promoter that are DEG in the same comparison (any tile size)",
    "one row per DMR - gene - comparison - tile size",
    "all genes with a DMR in promoter, exon or intron that are DEG in the same comparison",
    "SwissProt best blastp hit (reference/blastp_hits_swissprot_genes.txt); KEGG KO symbol if no SwissProt hit",
    "GO terms transferred from the SwissProt hit (reference/ccar2swissprotGO_long.txt)",
    "InterProScan v5 annotation (RNAseq_pipeline/16_KEGG_annotation)",
    "inverse = hypermethylated & down or hypomethylated & up (canonical promoter repression)"]})
write_xlsx(snakemake.output.xlsx, {"promoter_genes": prom_genes, "promoter_details": details,  # noqa: F821
                                   "all_dmr_deg_genes": all_genes, "README": readme}, freeze="B2", max_width=70)

# ---------------------------------------------------------------- staircase targets (inverse promoter genes)
inv = prom[prom.methylation_vs_expression.str.startswith("inverse")]
inv = inv.assign(tile=list(zip(inv.tiles, inv.start, inv.end)))
tg = (inv.groupby("gene_id")
      .agg(chr=("chr", "first"), region_start=("start", "min"), region_end=("end", "max"),
           dmr_tiles=("tile", lambda s: ";".join(f"{t}:{a}-{b}" for t, a, b in sorted(set(s)))),
           tile_sizes=("tiles", lambda s: " + ".join(tile_sorted(set(s)))),
           gene_start=("gene_start", "first"), gene_end=("gene_end", "first"), strand=("gene_strand", "first"),
           comparisons=("comparison", joined), methylation=("direction", joined), expression=("regulation", joined))
      .reset_index())
tg["symbol"] = tg.gene_id.map(annot.symbol).fillna(tg.gene_id)
tg["tss"] = tg.gene_start.where(tg.strand == "+", tg.gene_end).astype(int)
tg.to_csv(snakemake.output.targets, sep="\t", index=False)  # noqa: F821
print(prom_genes[["gene_id", "symbol", "swissprot_product", "methylation_vs_expression", "comparisons"]]
      .to_string(index=False))
