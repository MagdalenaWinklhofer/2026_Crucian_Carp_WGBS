# reference/: gene annotation tables used by the methylKit pipeline

Copied here on 2026-12-02 from folders of the earlier (bwameth) DNA workflow, which were removed from this
repository. The earlier workflow is kept in the old repository
`MagdalenaWinklhofer/WholeGenomeBisulphiteSequencing` (last commit 8ccc7c1, 2026-11-10). In that repository these
files were gitignored, so the copies here are the only versioned ones. None of them is written by a notebook in
the old repository either: they were inputs there too.

| File | Copied from | Content | Used by (config key) |
|---|---|---|---|
| `blastp_hits_swissprot_genes.txt` | `DNAseq_pipeline/13_protein_sequence/` (file dated 2024-10-18) | best SwissProt blastp hit per gene: gene_id, symbol, product (41,653 genes); read by notebooks 8_match_dmr_to_expression and 12_TMM_data_plot | `functional_annotation.swissprot`: gene names in tables, heatmaps and staircase |
| `ccar2swissprotGO_long.txt` | `DNAseq_pipeline/9_DMR_functional_annotation/` | gene_id → GO id, transferred from the SwissProt hit; identical to `RNAseq_pipeline/14_functional_annotation/ccar2swissprotGO_long.txt` (2024-07-11) | `functional_annotation.go`: step 14a |
| `go_data.txt` | `DNAseq_pipeline/9_DMR_functional_annotation/` | GO id, name, namespace; identical to `RNAseq_pipeline/14_functional_annotation/go_data.txt` (2024-07-11) | `functional_annotation.go_terms`: step 14a |
