# 15 methylKit: genomic context of DMRs and link to gene expression

This Snakemake pipeline takes the **differentially methylated regions (DMRs) from methylKit** and places them
in the *Carassius carassius* annotation v5. It compares the genes they hit with the **differentially
expressed genes (DEGs)** from the RNA-seq pipeline. It also redraws the DMR figures of the earlier
MethylScore analysis (DNAseq_pipeline notebooks `7_`, `8_`, `10_`, `12_`, `14_`) for the methylKit results,
in the same style.

- **Comparisons:** N to A (normoxia → anoxia), N to R (normoxia → reoxygenation), A to R (anoxia → reoxygenation)
- **Tile sizes:** 300 bp and 1,000 bp (each analysed separately)
- **Samples:** N1, N2, N3, N7 · A1, A2, A4, A7 · R2, R3, R7, R8 (R = 24R in the sequencing names)

---

## Contents

1. [Quick start](#1-quick-start)
2. [Folder structure](#2-folder-structure)
3. [Inputs](#3-inputs)
4. [Pipeline steps](#4-pipeline-steps)
5. [Definitions and design decisions](#5-definitions-and-design-decisions)
6. [Configuration](#6-configuration)
7. [Results summary (run of 16.11.2026)](#7-results-summary-run-of-16112026)
8. [Differences from the MethylScore notebooks](#8-differences-from-the-methylscore-notebooks)
9. [Known limitations and open points](#9-known-limitations-and-open-points)

---

## 1 Quick start

```bash
cd DNAseq_pipeline/13_methylkit

# with conda (environment: workflow/envs/python.yaml)
snakemake -s workflow/Snakefile --use-conda -c 6

# or without conda, with uv (as used during development)
uvx --from snakemake \
    --with pandas --with numpy --with matplotlib --with seaborn --with scikit-learn \
    --with openpyxl --with scipy --with matplotlib-venn --with conorm --with cairosvg \
    snakemake -s workflow/Snakefile -c 6

# dry run: show what would be (re)computed
snakemake -s workflow/Snakefile -n
```

A full run takes about 15 minutes. Most of that is step 08a (`extract_tile_methylation`, ~10 min with 8 cores),
which scans the ~12 GB of per-sample CpG bedGraphs, and step 14c, which reads the three pooled bedGraphs. Every other
step finishes within seconds to about a minute. The two scans only re-run when their target regions change.

The input files are read relative to `13_methylkit/`. The GTF must be in `annotation/` (see §3), and the
paths to the other DNAseq/RNAseq folders are set in `config/config.yaml`.

---

## 2 Folder structure

```
13_methylkit/
├── README.md
├── config/config.yaml           all settings and input paths
├── annotation/                  carcar_annotation_v5.gtf (391 MB, not in git)
├── data/                        inputs from the cluster (not in git, ~19 GB)
│                                methylKit tables: <name>_DMRs.txt, <comparison>_p20_q05_sites.txt;
│                                pooled bedGraphs {N,A,R}_pooled_mergedCpG.bedGraph;
│                                bedgraph/<sample>_mergedCpG.bedGraph (per sample, cluster step 08a; used by step 08a)
├── reference/                   SwissProt names + GO tables (in git; provenance in reference/README.md)
├── workflow/
│   ├── Snakefile                one block per results folder: 01-11 (panels), 12-13 (heatmaps), 14 (staircase), 00
│   ├── envs/python.yaml         conda environment
│   └── scripts/                 NN_<name>.py per step (number = results/NN_ folder) + shared helpers
│       ├── plot_style.py           figure style (colours, fonts, sizes, saving)
│       ├── utils.py                GTF reader, DEG tables, Excel export, BED scans, overview pages
│       └── expression_utils.py     TMM normalisation, gene names, Tukey test
└── results/                     all outputs (not in git); one plot per folder + the tables it uses
    ├── 01_gene_length_all/       panel A  + gene lengths
    ├── 02_promoter_rules/        panel B  + promoters, gene bodies, exons (02a)
    ├── 03_dmr_tiles_genes/       panel C  + DMR-gene pairs (03a)
    ├── 04_dmrs_per_gene/         panel D
    ├── 05_venn_dmr_genes/        panels E and H (Venn per gene region)
    ├── 06_gene_length_dmr/       panel F
    ├── 07_dmr_region_bars/       panel G  + DMR annotation (07a)
    ├── 08_dmr_patterns_upset/    UpSet (not on the overview) + tile methylation, patterns, replicate check (08a, 08b)
    ├── 09_venn_dmr_vs_deg/       panel I  + DMR vs DEG tables (09a)
    ├── 10_hyper_hypo/            panel J
    ├── 11_scatter_dmr_vs_deg/    panel K
    ├── 12_heatmap_whole_gene/    expression heatmaps, DMR anywhere in the gene (DMR + DEG genes; all DMR genes, 12b)
    ├── 13_heatmap_promoter/      expression heatmap, promoter DMR, quadrant in K
    ├── 14_staircase/             CpG staircase + promoter gene annotation, CpG tables (14a-d)
    └── 00_plot_overview/         overview page (panels A-K)
```

`annotation/`, `results/` and `.snakemake/` are listed in the repository `.gitignore`.

---

## 3 Inputs

| Input | Path (relative to `13_methylkit/`) | Content |
|---|---|---|
| methylKit DMRs | `data/{AvsN,RvsN,RvsA}_p20_q05_tiles{300,1000}bp_DMRs.txt` | `chr, start, end, strand, pvalue, qvalue, meth.diff`; 1-based tiles; `meth.diff` = treatment − control in % |
| Annotation | `annotation/carcar_annotation_v5.gtf` | Sjannie, v5 (08.07.2024); identical copy of `DNAseq_pipeline/7_match_dmr_to_gene/carcar_annotation_v5.gtf` of the earlier bwameth workflow, old repo MagdalenaWinklhofer/WholeGenomeBisulphiteSequencing |
| DESeq2 results | `../../RNAseq_pipeline/11_identify_DEG/comp_*.csv` | `baseMean, log2FoldChange, lfcSE, stat, pvalue, padj` per gene |
| Count matrix | `../../RNAseq_pipeline/9_create_GeneCountsMatrix/gene_matrix_count.csv` | featureCounts, 12 samples |
| SwissProt names | `reference/blastp_hits_swissprot_genes.txt` (provenance: `reference/README.md`) | best blastp hit per gene (41,653 genes) |
| GO terms | `reference/ccar2swissprotGO_long.txt`, `reference/go_data.txt` | gene → GO (via SwissProt), GO names |
| KEGG | `../../RNAseq_pipeline/16_KEGG_annotation/user_ko_definition.txt` | transcript → KO + definition |
| InterProScan | `../../RNAseq_pipeline/16_KEGG_annotation/ccar_annotation_v5.interproscan.tsv` | protein domains, annotation v5 |
| methylKit sites | `data/{AvsN,RvsN,RvsA}_p20_q05_sites.txt` | significant single CpGs per comparison: `chr, start, end, strand, pvalue, qvalue, meth.diff` (step 14b) |
| CpG methylation | `data/bedgraph/<sample>_mergedCpG.bedGraph` (step 08a only; MethylDackel `mergeContext` output of cluster step 08a, `/cluster/work/users/sjannies/bismark_alignment/methyldackel/merged/`) | per sample, per CpG (both strands merged): `chr, start (0-based), end, % methylated, methylated reads, unmethylated reads` (12 files, ~1 GB each) |

**About the DMR files.** The methylKit run that produced them is not part of this pipeline. `p20_q05` in
the file names probably means a methylation difference of ≥ 20 % and q ≤ 0.05; this is inferred from the
names, not checked. The comparison prefix gives the direction: `AvsN` = A − N (N to A), `RvsN` = R − N
(N to R), `RvsA` = R − A (A to R).

---

## 4 Pipeline steps

Every `results/NN_*` folder holds **exactly one plot** (PNG + SVG) and the tables that plot is built on. Steps
**01–11 are the overview panels**: up to 07 the folder number is the panel letter (01 = A … 07 = G); H is the second figure of step 05 (Venn per gene region, next to G); the UpSet plot of 08 is not on the page, so 09–11 are I–K. **12** and
**13** are the expression heatmaps (whole gene / promoter), **14** the CpG staircase, **00** the overview page
(runs last). Scripts are numbered like their folder, with a letter in run order where a folder has several
(`02a_gene_regions.py` makes the tables, `02b_promoter_rules.py` the plot). A table that several plots use sits
with the first plot built directly on it (e.g. the DMR–gene pairs in 03). Snakemake orders the jobs by their
inputs, not by number, so e.g. panel C (03) runs after the DMR annotation (07).

Figures are made only for the tile sizes in `plot_tiles` (config, default 300 bp); the tables cover all tile
sizes. The staircase figure (14) always shows the DMR tiles of both sizes.

### Overview panels (steps 01–11)

| Step | Panel | Rule / script | Plot | Content |
|---|---|---|---|---|
| 01 | A | `gene_length_all` | `gene_length_distribution.png/.svg` | log10 gene-length histogram of all genes with the median; also writes `gene_lengths.tsv` |
| 02 | B | `promoter_rules` | `promoter_rules.png/.svg` | genes with / without 5′ UTR, each with a 5,000 bp promoter; tables: gene regions (02a, below) |
| 03 | C | `dmr_tiles_genes` | `dmr_tiles_genes_<tiles>.png/.svg` | DMR tiles per comparison and the genes they belong to (e.g. 2,410 tiles → 1,321 genes, N to A, 300 bp); also `dmr_tiles_genes.tsv`; tables: DMR–gene pairs (03a, below) |
| 04 | D | `dmrs_per_gene` | `dmrs_per_gene_<tiles>.png/.svg` | genes per number of DMRs per gene, every value from 1 to the maximum, one bar per comparison (log y) |
| 05 | E, H | `venn_dmr_genes` | `venn_dmr_genes_<tiles>.png/.svg` (E); `venn_dmr_genes_regions_<tiles>.png/.svg` (H) | E: Venn of the genes with DMRs between the three comparisons. H: 2 × 2 grid with one Venn per gene region (genes with a DMR in the promoter / exon / intron of that gene) and a key; shows whether shared genes have their DMRs in the same region |
| 06 | F | `gene_length_dmr` | `gene_length_dmr_<tiles>.png/.svg` | gene length of all genes (green) and genes with DMRs, each as % of its own genes |
| 07 | G | `dmr_region_bars` | `dmr_region_bars_<tiles>.png/.svg` | DMRs per region type (promoter / exon / intron / intergenic) with n (%); also `dmr_region_summary.tsv` (all tile sizes, split by hyper/hypo); tables: DMR annotation (07a, below) |
| 08 | – | `dmr_patterns_upset` | `dmr_patterns_upset_<tiles>.png/.svg` | UpSet plot of DMR tiles per combination of comparisons; tables: tile methylation and patterns (08a, 08b, below). Two-comparison bars are named by pattern with the shared group in brackets: mid = all 4 replicates of the shared group move in the same direction, light = ≤ 3 of 4, pale = directions that do not fit the pattern; grey bars (1 or 3 comparisons) are not checked |
| 09 | I | `venn_dmr_vs_deg` | `venn_dmr_vs_deg_<tiles>.png/.svg` | genes with DMRs vs DEGs per comparison; top = DMR anywhere in the gene, bottom = DMR in the promoter; tables: DMR vs DEG (09a, below) |
| 10 | J | `hyper_hypo` | `hyper_hypo_<tiles>.png/.svg` | hyper- vs hypomethylated gene-associated DMR tiles |
| 11 | K | `scatter_dmr_vs_deg` | `scatter_dmr_vs_deg_<tiles>.png/.svg` | methylation difference vs log2FC of the DMR–DEG pairs of step 09a (one point per DMR and gene; marker = promoter / exon / intron); inverse promoter genes labelled |

Panels D, E, F, H, I and J count genes with a DMR in their promoter, an exon or an intron (DMR–gene pairs, 03a);
C and G count DMR tiles of any region. The table steps of the panel folders follow.

### 02a `gene_regions`: promoters and gene regions (in `02_promoter_rules/`)

**Script:** `02a_gene_regions.py`

Each gene gets a **promoter** of 5,000 bp upstream of its start, with or without 5′ UTR (see §5.2). The step
also writes BED files of promoters, gene bodies and exons. The exons are the union over all isoforms and include
UTR exons.

| Output | Content |
|---|---|
| `gene_regions.tsv` | per gene: 5′UTR flag, promoter length, rule and coordinates |
| `promoter_summary.tsv` | number of genes and promoter lengths per rule (plotted by 02b) |
| `promoters.bed`, `genes.bed`, `exons.bed` | 0-based, half-open BED; name = gene_id; used by step 07a to assign DMRs to regions (exons also by step 03a) |

**Gene length** (step 01) = genomic span of the `gene` row (`end − start + 1`), so it includes introns and UTRs
and covers all isoforms: the region a DMR has to overlap to "hit" the gene. The annotation has 45,667 genes and
82,557 transcripts; 17,701 genes have isoforms (up to 50).

### 07a `annotate_dmrs`: DMR categories (in `07_dmr_region_bars/`)

**Script:** `07a_annotate_dmrs.py` (one job per DMR file)

For every DMR, the step computes how many bp fall into promoters, exons, introns (gene body minus exons) and
intergenic space, pooling all genes and both strands. Each DMR then gets **one category**: the region type with
the most bp of the DMR (see §5.3).

| Output | Content |
|---|---|
| `<dataset>_DMRs_annotated.tsv` | DMR + bp per region, category, hyper/hypo, overlapping promoter / gene IDs |

### 03a `dmr_gene_table`: which DMR belongs to which gene (in `03_dmr_tiles_genes/`)

**Script:** `03a_dmr_gene_table.py`

This step builds **one row per DMR–gene pair**. A DMR can lie in the promoter of one gene and the intron of
another, so each row has two labels:

- `region_dmr`: category of the DMR as a whole (step 07a)
- `relation_to_gene`: where the DMR lies relative to **this** gene

Intergenic DMRs get one row with the **nearest gene** and its distance in bp.

| Output | Content |
|---|---|
| `dmr_gene_assignment.xlsx` | sheets `overview`, `README` and one per dataset (e.g. `AvsN_300bp`) |
| `<dataset>_dmr_gene_pairs.tsv` | the same tables as TSV (input for the panels and steps 08b, 09a) |

### 09a `dmr_vs_deg`: genes with DMRs vs. DEGs (in `09_venn_dmr_vs_deg/`)

**Script:** `09a_dmr_vs_deg.py`

- **DEG definition** as in `RNAseq_pipeline/11_identify_DEG.ipynb`: padj ≤ 0.05 and |log2FC| ≥ log2(1.3),
  rows with NA dropped. This reproduces the notebook's counts exactly: **1,265 (N to A), 580 (N to R),
  462 (A to R)**.
- **Gene sets:** genes with a DMR in their promoter, exon or intron, and separately genes with a DMR in their
  **promoter**.
- **Statistics:** one-sided Fisher's exact test for enrichment of DEGs among genes with DMRs. The background is
  all genes tested by DESeq2 (padj not NA). The output also gives the expected overlap.
- **Direction:** `methylation_vs_expression` = *inverse* (hyper & down, or hypo & up; classic promoter
  repression) or *same direction*.

| Output | Content |
|---|---|
| `dmr_vs_deg.xlsx` | `overview` (counts, expected overlap, odds ratio, p, gene IDs), `README`, one sheet per dataset with every DMR–DEG pair (promoter first); used by panel K (11), the heatmaps (12, 13) and step 14a |
| `dmr_vs_deg_summary.tsv` | overview as TSV |

The Venn (panel I) is 09b, the scatter (panel K) step 11.

### 14a `promoter_deg_genes`: annotation of the promoter DMR + DEG genes (in `14_staircase/`)

**Script:** `14a_promoter_deg_genes.py`

Every gene that has a DMR and is a DEG in the same comparison gets a functional annotation:

- **SwissProt** best blastp hit (symbol + product name)
- **KEGG** KO and definition
- **GO terms** split into biological process, molecular function and cellular component
- **InterPro** domains of annotation v5

| Output | Content |
|---|---|
| `promoter_dmr_deg_genes.xlsx` | `promoter_genes` (one row per gene), `promoter_details` (per DMR), `all_dmr_deg_genes` (DMR in any region), `README` |
| `staircase_targets.tsv` | promoter DMR + DEG genes with **inverse** methylation/expression; regions and tiles for the staircase |

### 14b–e `extract_cpgs` + `extract_bedgraph_cpgs` + `extract_sample_coverage` + `cpg_staircase`: CpG staircase plots with expression

**Scripts:** `14b_extract_cpgs.py`, `14c_extract_bedgraph_cpgs.py`, `14d_extract_sample_coverage.py`, `14e_cpg_staircase.py`

- **`extract_cpgs`** takes the significant CpGs of all three comparisons from the methylKit sites files
  (`data/*_p20_q05_sites.txt`) that lie in the target regions (`cpg_sites_targets.tsv`).
- **`extract_bedgraph_cpgs`** takes every CpG in the target regions from the pooled per-condition bedGraphs
  (`data/{N,A,R}_pooled_mergedCpG.bedGraph`) and computes the methylation difference per comparison
  (coverage-weighted: methylated / all reads, later minus earlier condition). A CpG is kept for a comparison if
  both conditions have ≥ `staircase_min_coverage` reads (`cpg_all_targets.tsv`).
- **`extract_sample_coverage`** takes the reads of every CpG in the target regions from the 12 per-sample
  bedGraphs (`cpg_bedgraph_dir`; `cpg_coverage_per_sample.tsv`). The coverage pages show the **mean reads per
  sample** in each condition (a sample without the CpG counts as 0), not the pooled sum.
- **`cpg_staircase`** draws one row per gene:
  - **left:** methylation difference (`meth.diff`, %) of each significant CpG as a stem, coloured by
    comparison (N to A, N to R, A to R; colours as in the heatmaps 12, 13). All other covered CpGs of the
    region are drawn behind them in the same colours as a faint shadow (alpha = `staircase_nonsig_alpha`,
    0.2), so the significant CpGs stand out against the background of the region. The x-axis is the distance
    from the TSS in gene orientation (negative = upstream). The strip above the plot shows the **DMR tiles, one
    row per tile size** (light = 300 bp, dark = 1,000 bp). A note gives the comparison, direction and tile
    sizes; the dashed line is the TSS when it lies inside the window.
  - **right:** TMM-normalised expression relative to the normoxia mean, with Tukey HSD
    (`**` p ≤ 0.0455 (2σ), `***` p ≤ 0.0027 (3σ)), as in `12_TMM_data_plot.ipynb`.

**Page layout:** one A4 page minus 2.5 cm margins (16 × 24.7 cm), genes in two columns, ordered by comparison
(N to A, N to R, A to R) and then hyper before hypo; a bar in the comparison colour before each gene title marks
the group. All stem plots share one y scale, fitted to the smallest and largest plotted methylation difference
(rounded out to 10 %). Each column has its own y titles; legend, the meaning of hyper/hypo and up/down, and the
Tukey note are at the bottom of the page.

The window spans all promoter DMR tiles of the gene, from both tile sizes. When a gene was found with
1,000 bp tiles, the window is 1 kb, and any 300 bp tiles inside it appear in the tile strip.
`drafts/` holds hand-made alternative layouts; the pipeline does not write or delete it.

| Output | Content |
|---|---|
| `cpg_sites_targets.tsv` | significant CpGs per target gene and comparison (chr, start, strand, meth.diff, qvalue) |
| `cpg_all_targets.tsv` | all covered CpGs per target gene and comparison from the bedGraphs (chr, start, meth.diff, cov1, cov2) |
| `cpg_coverage_per_sample.tsv` | reads per CpG and sample in the target regions (gene_id, start, sample, condition, cov) |
| `staircase_tmm_inverse_promoter_genes.png/.svg` | figure |
| `staircase_tmm_inverse_promoter_genes_tracks_coverage_p1/p2.png/.svg` | figure with a short coverage track per gene (mean reads per sample); methylation as in the main figure (N, A, R side by side) |
| `tmm_tukey_inverse_promoter_genes.tsv` | Tukey p-values |

### 12 `heatmap_whole_gene` and 13 `heatmap_promoter`: expression heatmaps

**Scripts:** `12_heatmap_whole_gene.py`, `13_heatmap_promoter.py` (one job per plotted tile size); both call
`dmr_heatmap.py`

Clustered heatmaps as in `8_match_dmr_to_expression.ipynb`, of the genes that have a DMR **and** are a DEG **in the
same comparison** (DMR–DEG pair sheets of `dmr_vs_deg.xlsx`, 09a), pooled over the three comparisons:

- **12, whole gene:** DMR in the promoter, an exon or an intron; `*` = DMR in the promoter (300 bp: 50 genes,
  24 with `*`)
- **13, promoter:** DMR in the promoter only. A second colour strip, *methylation vs expression*, shows
  **inverse** (light grey: more methylation and less expression, or less methylation and more expression; upper
  left / lower right in the scatter, panel K), **same direction** (dark brown: more and more, or less and less) or
  **mixed** (light tan: the gene's promoter DMRs or comparisons disagree). Inverse promoter genes are the staircase genes
  (14).
- **rows:** z-scored TMM expression (genes with ≥ `min_total_counts`), labelled with the SwissProt symbol
- **row colours:** comparison (orange N to A, green N to R, blue A to R; when a gene is in several comparisons,
  N to A wins, as in the notebook)
- **sample labels:** sex (black = male, red = female)

| Output | Content |
|---|---|
| `heatmap_whole_gene_<tiles>.png/.svg`, `heatmap_promoter_<tiles>.png/.svg` | figures, 16 cm wide, at most 24.7 cm tall (A4 minus 2.5 cm margins), legend below |
| `heatmap_all_dmr_genes_<tiles>.png/.svg`, `…_tmm.tsv` (rule `heatmap_all_dmr_genes`, script `12b_heatmap_all_dmr_genes.py`) | expression pattern of **all** genes with a DMR in the promoter, an exon or an intron (any comparison, no DEG filter): z-scored TMM per gene, clustered as above, no gene names and no values in the cells; 12 × 16 cm |
| `heatmap_*_<tiles>_tmm.tsv` | the plotted TMM values with labels, comparisons (promoter: + `methylation_vs_expression`) |

### 08a–b `extract_tile_methylation` + `dmr_patterns`: methylation patterns across comparisons (in `08_dmr_patterns_upset/`)

**Scripts:** `08a_extract_tile_methylation.py`, `08b_dmr_patterns.py`

- **`extract_tile_methylation`** computes the mean % methylation of every DMR tile (all comparisons, both tile
  sizes; 6,791 tiles) in every sample, from the 12 per-sample CpG bedGraphs. methylKit tiles lie on a fixed
  grid, so each CpG is mapped to its tile by arithmetic and looked up in a hash (one `awk` pass per file,
  8 files at a time). CpGs with < `tile_min_cpg_coverage` (3) reads are skipped, as with `methRead(mincov = 3)`;
  tile methylation = 100 × methylated reads / all reads of its CpGs (coverage-weighted, as methylKit tiles).
- **`dmr_patterns`** classifies every tile by the comparisons it is a DMR in and the sign of `meth.diff`:

| Pattern | Definition |
|---|---|
| transient | N to A, reversed in A to R (opposite sign), not in N to R |
| persistent | N to A and N to R, same sign, not in A to R |
| late | N to R and A to R, same sign, not in N to A (arises after reoxygenation) |
| progressive | N to A and A to R, same sign |
| N to A only / N to R only / A to R only | DMR in one comparison |
| other | any other combination |

  Genes get the pattern of their linked tiles (DMR–gene pairs, 03a); `main_pattern` = most frequent, `mixed` on a tie.

- **Replicate check.** The comparisons share sample groups, so one unusual sample in a shared group can create a
  two-comparison pattern on its own (§5.7). For each tile of the three two-comparison patterns, the shared group
  (transient → A, persistent → N, late → R) is compared with the mean of the other two groups:
  `all_replicates_consistent` = every replicate lies on the expected side; `one_sample_driven` = the effect
  falls below half after dropping the most extreme replicate.

| Output | Content |
|---|---|
| `tile_methylation_per_sample.tsv` | per sample × tile: number of CpGs, mean % methylation |
| `tile_patterns_<tiles>.tsv` | per tile: `meth.diff` in each comparison, pattern, replicate flags (plotted by 08c) |
| `gene_patterns_<tiles>.tsv` | per gene: tiles per pattern, main pattern |
| `replicate_check_<tiles>.tsv` | per checked tile: effect, replicates on the expected side, per-sample values |
| `pattern_summary.tsv` | tiles and genes per pattern, replicate check counts |

### 00 `plot_overview`: overview page (runs last)

**Script:** `00_plot_overview.py` (one job per plotted tile size)

Puts the panel SVGs of steps 01–11 on one page of A4 minus 2.5 cm margins (16 × 24.7 cm), at the top of the
page, at their original size and as close together as possible. Panels stay vector graphics.

Layout: row 1 A, B, C · row 2 D, E · row 3 F, G · row 4 H, I · row 5 J, K. A, B and C share height and
vertical margins (`plot_style.ROW1_MARGIN_*`), so their plot frames line up.

**Background tints** show what a panel counts: light grey (`plot_style.TILE_BG`) = DMR tiles (G), very faint
brown (`GENE_BG`) = genes (A, B, D, E, F, H, I, J, K). Panel C shows both on these two backgrounds and is the key. The
tint is set on the overview page only (`BACKGROUNDS` in `00_plot_overview.py`) as a box with rounded corners, the
same height for all boxes of a row; the single panel files stay white.

To add a panel: add a step that makes its SVG, add the SVG to the `plot_overview` input in the Snakefile and a
line to `LAYOUT` in the script.

| Output | Content |
|---|---|
| `overview_<tiles>.svg/.png` | overview page per plotted tile size (default: 300 bp) |

---

## 5 Definitions and design decisions

### 5.1 No short / long gene classes

Earlier versions split genes into short and long (at the median, 6,984 bp, until 30.11.2026, then at the
5,199 bp split of a two-component Gaussian mixture) and gave short genes 2–5 kb promoters and long genes 5 % of
their length. Since 30.11.2026 all genes are treated alike: every gene gets a 5 kb promoter (§5.2).

### 5.2 Promoter

The promoter is the region **upstream of the gene start**, strand-aware: before `start` on the + strand,
after `end` on the − strand. It is clipped at position 1 of the scaffold (4 promoters).

|  | with 5′ UTR | without 5′ UTR |
|---|---|---|
| **promoter** | 5,000 bp (21,492 genes) | 5,000 bp (24,175 genes) |

- A gene counts as having a UTR if **any transcript has a `five_prime_utr`** (the promoter is on the 5′ side).
- Gene start = start of the most upstream transcript. In 448 genes the most upstream 5′ UTR does not start
  exactly at the gene start (because of isoforms); the promoter is still placed upstream of the gene start.
- The length is set separately for genes with and without 5′ UTR (`promoter.with_utr_bp`, `without_utr_bp`);
  both are 5,000 bp at present.

### 5.3 DMR categories

| Region type | Definition |
|---|---|
| promoter | any promoter (§5.2) |
| exon | any exon of any isoform (UTR exons included) |
| intron | inside a gene body, but not in an exon |
| intergenic | not in a gene body or promoter |

A tile of 300 or 1,000 bp often overlaps several region types. With `dmr_assignment: "majority"` (default)
the region type with the **most bp** of the DMR wins; ties go to the first in promoter > exon > intron >
intergenic. The same rule decides `relation_to_gene` in step 03a. `"priority"` instead lets the first region
type with ≥ 1 bp overlap win (promoter > exon > intron > intergenic), the precedence used by
`genomation::annotateWithGeneParts`; with it, a 1 kb tile that touches an exon by a few bp counts as exonic.
The bp per region type are always kept in the tables.

### 5.4 Direction of methylation and expression

All comparisons point from the earlier to the later condition:

| Comparison | methylKit | DESeq2 file | log2FC |
|---|---|---|---|
| N to A | `AvsN`: A − N | `comp_anoxia_normoxia.csv` | log2(A/N) |
| N to R | `RvsN`: R − N | `comp_reoxygenation_normoxia.csv` | log2(R/N) |
| A to R | `RvsA`: R − A | `comp_anoxia_reoxygenation.csv` | **log2(R/A)** |

The direction of `comp_anoxia_reoxygenation.csv` is not obvious from its name. It was checked: its log2FC
correlates with log2(A/N) − log2(R/N) at r = −0.999, so it holds log2(R/A).

*hyper* = `meth.diff` > 0, *hypo* < 0; *up* = log2FC > 0, *down* < 0.
**Inverse** = hyper & down or hypo & up (methylation represses expression).

### 5.5 Coordinates

methylKit tiles and the GTF are 1-based and closed. BED outputs are 0-based and half-open. Overlaps are
computed on merged intervals. The CpG bedGraphs are 0-based (CpG position = start + 1).

### 5.6 Linking DMRs to genes

A DMR is linked to every gene whose promoter or gene body it overlaps by ≥ 1 bp (`gene_min_overlap_fraction:
0`). About 11 % of DMRs are linked to more than one gene, mostly through the long 5 kb promoters of short genes.
With `gene_min_overlap_fraction: 0.5` a DMR is only linked to genes that contain at least half of it (300 bp
tiles: 1,084 → 1,052 genes with DMRs in N to A; 1,000 bp: 316 → 275).

### 5.7 Comparisons are not independent

The three comparisons share sample groups (N in N to A and N to R; A in N to A and A to R; R in N to R and A to R).
A tile where one group is unusual, by biology or by noise in one sample, is significant in both comparisons that
contain that group. Overlaps between comparisons (UpSet, step 08) are therefore much larger than for independent
gene sets (11–37×), and a hypergeometric test against random genes is the wrong null model. Step 08b checks the
replicates of the shared group instead.

### 5.8 Figure style

All figures follow the DNAseq_pipeline notebooks (`plot_style.py`):

- seaborn `whitegrid`, `context="paper"`, 8 pt Calibri (read from `C:\Windows\Fonts` under WSL; falls back to
  DejaVu Sans with a warning)
- sizes in cm (17 cm = full page width)
- colours: blue-grey `#99B1BD`, `#778899`, `#1A4870` for methylation; green `#AFD198` for RNA/DEGs; `Set2`
  for N / A / R
- saved as SVG plus PNG at 400 dpi (`plot_style.DPI`); the overview page is rendered to PNG with cairosvg

---

## 6 Configuration

All settings are in `config/config.yaml`:

| Key | Default | Meaning |
|---|---|---|
| `annotation` | `annotation/carcar_annotation_v5.gtf` | GTF |
| `dmr_dir` | `data` | folder with `<name>_DMRs.txt`; every matching file is processed |
| `plot_tiles` | `["300bp"]` | tile sizes that get figures (panels, overview page, heatmap); tables always cover all tile sizes. Add `"1000bp"` to plot the 1,000 bp tiles as well |
| `utr_feature` | `five_prime_utr` | GTF feature that defines "has a UTR" |
| `promoter.with_utr_bp` | 5000 | promoter of genes with a 5′ UTR |
| `promoter.without_utr_bp` | 5000 | promoter of genes without a 5′ UTR |
| `dmr_assignment` | `"majority"` | `"majority"` or `"priority"` (§5.3) |
| `gene_min_overlap_fraction` | 0 | minimum fraction of a DMR in a gene's promoter + body to link it to that gene (§5.6) |
| `deg.padj_threshold` / `deg.fold_threshold` | 0.05 / 1.3 | DEG definition |
| `deg.files` | see file | DESeq2 result per methylKit comparison prefix |
| `functional_annotation.*` | see file | SwissProt, KEGG, GO, InterPro sources |
| `expression.counts` / `min_total_counts` | see file / 50 | count matrix, minimum total counts per gene |
| `cpg_bedgraph_dir` | `data/bedgraph` | per-sample CpG bedGraphs `<sample>_mergedCpG.bedGraph` (step 08a only) |
| `tile_min_cpg_coverage` | 3 | min reads of a CpG to count for the per-sample tile methylation (step 08a) |
| `staircase_flank_bp` | 0 | extra bp shown left and right of the DMR in the staircase plots (DMR tiles are then shaded) |
| `bedgraph_dir` | `data` | pooled per-condition bedGraphs `<N|A|R>_pooled_mergedCpG.bedGraph` (step 14c) |
| `staircase_min_coverage` | 10 | minimum reads per condition for a non-significant CpG to be drawn |
| `staircase_nonsig_alpha` | 0.2 | transparency of the non-significant CpGs in the staircase plot |

Snakemake re-runs only what is affected by a change. For example, changing the promoter rule reruns steps
02–09, but `extract_cpgs` only re-runs if the target genes change.

---

## 7 Results summary (run of 30.11.2026, short/long split 5,199 bp)

### DMR location (step 07a / panel G, majority rule)

| Region | Share of DMRs, 300 bp tiles | 1,000 bp tiles |
|---|---|---|
| intergenic | 52–55 % | 58–61 % |
| intron | 25–27 % | 23–25 % |
| promoter | 14–16 % | 14–15 % |
| exon | 5 % | 2 % |

### Genes with DMRs vs. DEGs (step 09a / panel I, 300 bp tiles)

| Comparison | Genes with DMR (tested in DESeq2) | DEGs | Overlap (expected) | Promoter overlap (expected) |
|---|---|---|---|---|
| N to A | 1,041 (901) | 1,265 | 19 (30.8) | 3 (10.2) |
| N to R | 989 (840) | 580 | 10 (13.4) | 2 (4.1) |
| A to R | 975 (851) | 462 | 3 (10.4) | 0 (3.3) |

With 1,000 bp tiles the overlaps are 2 / 4 / 1 (promoter 0 / 1 / 1). **No comparison shows enrichment of DEGs
among genes with DMRs** (one-sided Fisher p ≥ 0.62); all overlaps are at or below the expected number, except
A to R promoter with 1,000 bp tiles (1 vs 1.0 expected; odds ratios ≤ 1.04).

### Patterns across comparisons (step 08b / panel H)

| Pattern | Tiles, 300 bp | of which all replicates of the shared group agree | Tiles, 1,000 bp | agree |
|---|---|---|---|---|
| transient | 476 | 268 (56 %) | 131 | 78 (60 %) |
| persistent | 524 | 337 (64 %) | 148 | 87 (59 %) |
| late | 576 | 364 (63 %) | 163 | 109 (67 %) |
| N to A / N to R / A to R only | 1,377 / 1,212 / 1,070 | | 341 / 434 / 297 | |
| progressive / other | 15 / 18 | | 4 / 5 | |

About 11–17 % of the two-comparison tiles are `one_sample_driven`. Almost all tiles shared between N to A and
A to R change in opposite directions (transient), and almost all tiles shared between N to A and N to R in the
same direction (persistent).

### Promoter DMR + DEG genes (step 14a)

| Gene | Symbol | Protein | Comparison | Methylation / expression |
|---|---|---|---|---|
| ccar_ua05-g5416 | EFC12 | EF-hand calcium-binding domain-containing protein 12 | N to A | hyper / down (log2FC −4.6) |
| ccar_ub21-g42230 | S35F2 | solute carrier SLC35F2 | N to A | hyper / down (−1.2) |
| ccar_ub20-g41546 | CHST3 | chondroitin 6-sulfotransferase | N to A | **hypo / up** (+0.9) |
| ccar_ua10-g9933 | none | no SwissProt hit; InterPro: transposase, helix-turn-helix domain | N to R | hyper / down (−4.7) |
| ccar_ub02-g24872 | HES6 | transcription cofactor HES-6 (Notch pathway, bHLH) | A to R | hyper / down (−1.3) |
| ccar_ub22-g43226 | K1C18 | keratin 18 | N to R | hyper / up (*same direction*) |

Five of the six show the **inverse** pattern; they are shown in the staircase figure (step 14). All six are
short genes. CSR2B (KAT14, ccar_ua09-g8994; 6,840 bp) dropped out with the 5,199 bp split: it is now a long
gene, its promoter shrank from 5,000 to 342 bp and no longer contains the DMR. HES6 and CSR2B carry GO terms
that were significantly enriched among the DEGs
(`RNAseq_pipeline/14_functional_annotation/GO_enrichment_overview.csv`):

- **HES6:** "regulation of neurogenesis", "RNA Pol II cis-regulatory region DNA binding", "DNA-binding
  transcription factor activity"
- **CSR2B:** "negative regulation of transcription by RNA Pol II"

---

## 8 Differences from the MethylScore notebooks

| Topic | Notebooks (MethylScore) | This pipeline (methylKit) |
|---|---|---|
| DMR → gene | DMR inside gene ± 5 % (`7_` cell 7) | promoter (§5.2), exon or intron |
| Gene length / coordinates | longest transcript | `gene` row (all isoforms) |
| Location (panel C) | compares plain coordinates, so start and stop are swapped on the − strand | strand-aware; "after stop" no longer exists |
| DMRs per gene (panel D) | counts DMR rows | counts genes |
| Metagene (panel E) | gene ± 5 % scaled to 0–1 | promoter scaled to 25 % + gene body 0–1 |
| Heatmap rows | all genes with DMRs (53) | genes with DMRs that are DEG (~2,300 DMR genes would be unreadable) |
| Heatmap values | z-score of raw counts | z-score of TMM-normalised counts |
| Heatmap `*` | significant TMM change (`13_sig_TMM_protein_seq.tsv`) | DMR in the promoter |
| Hyper/hypo | mean methylation ratio from MethylScore clusters | sign of methylKit `meth.diff` |

---

## 9 Known limitations and open points

- **The methylKit run is not part of this pipeline.** The settings behind `p20_q05`, and the tiling and
  normalisation, should be documented where the DMR files were produced.
- **Promoter lengths:** a 5 kb promoter is longer than many genes (median gene length 7.0 kb) and often
  reaches into the neighbouring gene, so one DMR can be linked to several genes.
- **Unannotated scaffolds:** 12 small scaffolds (`scaffold_5`, `_16`, …) have DMRs but no genes, so these DMRs
  are always intergenic (2–8 per file).
- **Gene names:** names come from the best SwissProt blastp hit, which may be a paralogue. ccar_ua10-g9933 has
  no SwissProt or KEGG hit; it is identified only by its InterPro domains (transposase).
- **TMM normalisation** uses `conorm`, as in notebook `12_`. `expression_utils.py` contains a small shim so that
  `conorm` works with numpy ≥ 2 (`interpolation=` → `method=`); the results are unchanged.
- **Sex is confounded with condition.** All A fish are male, all R fish are female, N has 3 males and 1 female
  (N2). Differences between A and R, and between N and R, can be sex differences. At the `late` and `N to R
  only` tiles N2 resembles the male N fish rather than the R group (median position −0.07 to −0.03 on a scale male
  N = 0, R = 1), which argues against a pure sex effect, but this rests on one female.
- **Per-sample tile methylation (step 08a)** is coverage-weighted like methylKit's, but without methylKit's
  upper coverage filter (99.9th percentile), so it can differ slightly from `meth.diff`.
- **`matplotlib-venn` ≥ 1.0:** `venn2_unweighted` fails with this version, so unweighted two-set Venn diagrams
  are drawn with `plot_style.venn2_equal`.
