"""Shared helpers: TMM expression (as in notebook 12_TMM_data_plot.ipynb of the earlier workflow) and gene names
(as in 8_match_dmr_to_expression.ipynb: SwissProt blastp symbol, first part before '_')."""
import numpy as np
import pandas as pd

SAMPLE_ORDER = ["N1", "N2", "N3", "N7", "A1", "A2", "A4", "A7", "R2", "R3", "R7", "R8"]
SEX = {"N1": "M", "N2": "F", "N3": "M", "N7": "M", "A1": "M", "A2": "M", "A4": "M", "A7": "M",
       "R2": "F", "R3": "F", "R7": "F", "R8": "F"}
CONDITION = {"N": "Normoxia", "A": "Anoxia", "R": "Reoxygenation"}


def _numpy2_shim():
    """conorm (TMM) calls np.nanquantile(..., interpolation=...), removed in numpy 2 -> map to method=."""
    if getattr(np.nanquantile, "_shim", False):
        return
    orig = np.nanquantile

    def nanquantile(*args, interpolation=None, **kw):
        if interpolation is not None:
            kw.setdefault("method", interpolation)
        return orig(*args, **kw)

    nanquantile._shim = True
    np.nanquantile = nanquantile


def tmm_expression(counts_csv, min_total=50):
    """featureCounts matrix -> TMM-normalised counts (conorm.tmm), genes with >= min_total counts."""
    _numpy2_shim()
    import conorm

    expr =pd.read_csv(counts_csv, index_col=0).reindex(columns=SAMPLE_ORDER)
    expr = expr[expr.sum(axis=1) >= min_total]
    return conorm.tmm(expr)


def gene_names(swissprot_txt, kegg_txt=None):
    """gene_id -> (symbol, product). Falls back to the KEGG KO symbol if there is no SwissProt hit."""
    sp = pd.read_csv(swissprot_txt, sep="\t", index_col=0)
    names = pd.DataFrame({"symbol": sp.symbol.str.split("_").str[0], "uniprot_id": sp.symbol,
                          "product": sp["product"]})
    if kegg_txt:
        ko = kegg_table(kegg_txt)
        missing = ko.index.difference(names.index)
        fb = ko.loc[missing].dropna(subset=["ko_definition"])
        names = pd.concat([names, pd.DataFrame({
            "symbol": fb.ko_definition.str.split(";").str[0].str.split(",").str[0].str.strip(),
            "uniprot_id": "", "product": "(KEGG) " + fb.ko_definition})])
    return names


def kegg_table(kegg_txt):
    """user_ko_definition.txt (KofamKOALA / GhostKOALA style) -> gene_id, ko_id, ko_definition (first hit)."""
    ko = pd.read_csv(kegg_txt, sep="\t", header=None, usecols=[0, 1, 2], names=["tx", "ko_id", "ko_definition"],
                     dtype=str)
    ko["gene_id"] = ko.tx.str.replace(r"\.t\d+.*$", "", regex=True)
    ko = ko.dropna(subset=["ko_id"]).drop_duplicates("gene_id")
    return ko.set_index("gene_id")[["ko_id", "ko_definition"]]


def symbol(names, gene_id):
    try:
        s = names.at[gene_id, "symbol"]
        return s if isinstance(s, str) and s else "unknown"
    except KeyError:
        return "unknown"


def relative_deviation(tmm, gene_ids):
    """Long table of TMM / mean(normoxia) per gene, as in 12_TMM_data_plot.ipynb."""
    t = tmm.reindex(gene_ids).dropna(how="all")
    long = t.reset_index(names="Geneid").melt(id_vars="Geneid", var_name="sample", value_name="measurement")
    long["condition"] = long["sample"].str[0].map(CONDITION)
    norm = long[long.condition == "Normoxia"].groupby("Geneid").measurement.mean()
    long["rel_deviation"] = long.measurement / long.Geneid.map(norm)
    return long


def tukey(long):
    """Tukey HSD per gene -> {gene: {(cond1, cond2): p}}."""
    from scipy.stats import tukey_hsd

    conds = ["Normoxia", "Anoxia", "Reoxygenation"]
    out = {}
    for g, d in long.groupby("Geneid"):
        samples = [d.loc[d.condition == c, "rel_deviation"].to_numpy() for c in conds]
        if any(len(s) < 2 for s in samples) or np.isnan(np.concatenate(samples)).any():
            continue
        res = tukey_hsd(*samples)
        out[g] = {(conds[i], conds[j]): res.pvalue[i, j] for i in range(3) for j in range(i + 1, 3)}
    return out


def sig_cat(p):
    """Stars as in 12_TMM_data_plot.ipynb (2 sigma = **, 3 sigma = ***)."""
    if p <= 0.0027:
        return "***"
    if p <= 0.0455:
        return "**"
    return ""
