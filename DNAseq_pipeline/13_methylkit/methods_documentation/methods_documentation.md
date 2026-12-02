# Methods documentation: 13_methylkit

Genomic context of methylKit DMRs in *Carassius carassius* and their link to gene expression.

Status: run of 16.11.2026; replicate check (section 9) and the N2 check (section 13) updated 02.12.2026 with the
per-sample bedGraphs of the Bismark/MethylDackel run. Pipeline: `DNAseq_pipeline/13_methylkit`
(Snakemake; how to run it and all file names are in `README.md`).

---

## Contents

1. [What the pipeline does](#1-what-the-pipeline-does)
2. [Input data](#2-input-data)
3. [Gene annotation and gene length](#3-gene-annotation-and-gene-length)
4. [Short and long genes](#4-short-and-long-genes)
5. [Promoter definition](#5-promoter-definition)
6. [Assigning DMRs to genomic regions](#6-assigning-dmrs-to-genomic-regions)
7. [Linking DMRs to genes](#7-linking-dmrs-to-genes)
8. [Genes with DMRs and their overlap between comparisons](#8-genes-with-dmrs-and-their-overlap-between-comparisons)
9. [Methylation patterns across comparisons and replicate check](#9-methylation-patterns-across-comparisons-and-replicate-check)
10. [DMRs and differentially expressed genes](#10-dmrs-and-differentially-expressed-genes)
11. [Candidate genes, staircase plots and heatmap](#11-candidate-genes-staircase-plots-and-heatmap)
12. [Figures](#12-figures)
13. [What to be careful about when interpreting the results](#13-what-to-be-careful-about-when-interpreting-the-results)
14. [Settings that change the results](#14-settings-that-change-the-results)
15. [Draft methods text](#15-draft-methods-text)

---

## 1 What the pipeline does

The pipeline takes differentially methylated regions (DMRs) called by methylKit and answers four questions:

1. **Where are the DMRs?** In promoters, exons, introns or between genes.
2. **Which genes do they belong to?**
3. **How do the DMRs of the three comparisons relate to each other?** Same tiles, same or opposite direction.
4. **Do genes with DMRs change their expression?** Comparison with the DEGs from the RNA-seq pipeline.

| | |
|---|---|
| Comparisons | **N to A** (normoxia → anoxia), **N to R** (normoxia → reoxygenation), **A to R** (anoxia → reoxygenation) |
| Tile sizes | 300 bp and 1,000 bp, always analysed separately |
| Samples | N1, N2, N3, N7 · A1, A2, A4, A7 · R2, R3, R7, R8 (4 per condition) |
| Annotation | *C. carassius* annotation v5 (Sjannie, 08.07.2024): 45,667 genes, 82,557 transcripts |

Each comparison points from the earlier to the later condition. **Hyper** means methylation is higher in
the later condition (`meth.diff` > 0), **hypo** means lower.

---

## 2 Input data

| Input | Content |
|---|---|
| methylKit DMR tables (6 files) | one row per DMR tile: `chr, start, end, pvalue, qvalue, meth.diff` (% difference, later − earlier) |
| GTF annotation v5 | genes, transcripts, exons, CDS, 5′ and 3′ UTRs |
| DESeq2 results (RNA-seq) | log2 fold change and adjusted p-value per gene, per comparison |
| Per-sample CpG bedGraphs (12 files, ~12 GB; MethylDackel `mergeContext`) | methylated and unmethylated reads per CpG, per sample, both strands merged |
| Count matrix, SwissProt, KEGG, GO, InterPro | expression and functional annotation of candidate genes |

**The methylKit run itself is not part of this pipeline.** The file names (`p20_q05`) suggest a minimum
methylation difference of 20 % and q ≤ 0.05, but this is inferred from the names, not verified. The tiling,
coverage filters and normalisation used in methylKit must be documented where the DMR files were produced.

Direction of the comparisons, checked against the data:

| Comparison | methylKit file | DESeq2 file | log2FC |
|---|---|---|---|
| N to A | `AvsN`: A − N | `comp_anoxia_normoxia.csv` | log2(A/N) |
| N to R | `RvsN`: R − N | `comp_reoxygenation_normoxia.csv` | log2(R/N) |
| A to R | `RvsA`: R − A | `comp_anoxia_reoxygenation.csv` | log2(R/A) |

The direction of `comp_anoxia_reoxygenation.csv` is not obvious from its name. Its log2FC correlates with
log2(A/N) − log2(R/N) at r = −0.999, so it holds log2(R/A).

---

## 3 Gene annotation and gene length

The GTF is read once per step by a shared reader (`gtf_utils.read_gtf`). The annotation is internally
consistent: every transcript, exon, CDS and UTR row belongs to an existing gene and transcript and lies
within its coordinates. 17,701 genes have more than one isoform (up to 50).

**Gene length** is the genomic span of the `gene` row (`end − start + 1`). It therefore includes introns and
UTRs and covers all isoforms. This is the region a DMR has to overlap to count as "in the gene", so it is the
relevant length here (not the mRNA or CDS length).

The median gene length is **6,984 bp**; lengths range from 25 bp to 713 kb and are strongly right-skewed.

---

## 4 Short and long genes

Genes are classified as **short** (length ≤ median, 6,984 bp) or **long**. This classification is used only
to choose the promoter length (section 5).

### Why the median

To check whether there is a natural boundary between short and long genes, a two-component **Gaussian
mixture model (GMM)** was fitted to log10(gene length). (Figure: overview panel A.)

How the GMM works, step by step:

1. Gene lengths are log10-transformed, because on the log scale they look roughly bell-shaped.
2. The model assumes the genes come from **two overlapping bell curves** and finds the best mean, width and
   weight for each.
3. For a fine grid of lengths, it calculates the probability that a gene of that length belongs to the
   short-gene curve.
4. The **split** is the length where both curves are equally likely (probability 0.5): **5,199 bp**.

Results:

| | Short-gene curve | Long-gene curve |
|---|---|---|
| Median of the curve | 2,335 bp | 15,405 bp |
| Weight | 45 % | 55 % |

The **weights (45 % / 55 %)** say how much of the whole distribution each curve accounts for. They are not
the share of genes on each side of the split: because the curves overlap, 41.7 % of genes lie below the
split and 58.3 % above it.

**The GMM does not show two gene populations.** Two components fit slightly better than one by BIC
(86,111 vs 86,278), but with 45,667 genes even a single skewed peak is usually fitted better by two curves,
and the two curves overlap heavily. Any short/long cut-off is therefore a choice, not a natural boundary.
The **median** was chosen because it gives two equally sized groups. Alternatives: tertiles (3,760 /
12,541 bp) or the GMM split (5,199 bp); the cut-off can be changed in the configuration.

---

## 5 Promoter definition

The promoter is the region **upstream of the gene start**, strand-aware: before the gene start on the
+ strand, after the gene end on the − strand. Its length depends on gene length and on whether the gene has a
5′ UTR (any transcript with a `five_prime_utr` feature):

| | with 5′ UTR | without 5′ UTR |
|---|---|---|
| **short gene** | 2,000 bp (6,715 genes) | 5,000 bp (16,120 genes) |
| **long gene** | 5 % of gene length (14,777 genes; median 876 bp) | 5 % of gene length (8,055 genes; median 920 bp) |

(Figure: overview panel B.)

- **`long_fraction` = 0.05**: a long gene's promoter is 5 % of its own length. A 20 kb gene gets 1 kb, a
  100 kb gene 5 kb. The shortest long gene (~7 kb) gets ~350 bp; the longest (713 kb) gets 35.7 kb.
- **Clipping at the scaffold start:** 4 genes start closer than 5 kb to the beginning of their scaffold;
  their promoters are cut at position 1 (174, 1,514, 3,024 and 4,053 bp instead of 5,000 bp).
- **Scaffold end:** promoters of − strand genes can extend past the end of a scaffold, because scaffold
  lengths are not known to the pipeline. This has no effect on the results: no DMR can lie there.
- **Empty promoters:** the code guards against genes starting at position 1 (promoter of length 0). This does
  not occur in this annotation; all 45,667 genes have a promoter.
- In 448 genes the most upstream 5′ UTR does not start exactly at the gene start (because of isoforms). The
  promoter is still placed upstream of the gene start.

**Consequence:** long genes get *shorter* promoters (often < 1 kb) than short genes (2–5 kb). For short genes
without a 5′ UTR the promoter is often longer than the gene itself.

---

## 6 Assigning DMRs to genomic regions

### Region types

| Region | Definition |
|---|---|
| promoter | any promoter (section 5) |
| exon | any exon of any isoform (union over isoforms; UTR exons included) |
| intron | inside a gene body, but not in an exon |
| intergenic | not in a gene body or promoter |

### Counting base pairs per region

For every DMR the pipeline counts how many bp fall into each region type, pooling all genes and both strands.

1. **Merging.** Overlapping regions of one type are merged into non-overlapping blocks per scaffold, so that
   no base is counted twice (exons of different isoforms overlap, as do neighbouring genes and promoters).
2. **Running total.** For each block, the number of covered bp before it is stored.
3. **Coverage up to a position.** A binary search finds the last block starting before a position; the
   covered bp up to that position = running total + the part of that block before the position.
4. **Overlap of a DMR** = covered bp up to the DMR end − covered bp up to the DMR start. Two lookups per DMR,
   regardless of how many exons lie in between.

Example: merged exon blocks 100–300 and 500–600, DMR 250–550 → 250 − 150 = 100 bp in exons (50 bp in each
block).

Intron bp = gene-body bp − exon bp; intergenic bp = DMR length − bp in (promoter or gene body).

**Coordinates:** methylKit tiles and the GTF count from 1 and include both ends; BED files and the merged
blocks count from 0 and exclude the end. The DMR start is shifted by 1 before comparing; otherwise every
overlap would be off by one base.

### One category per DMR: the majority rule

A 300 or 1,000 bp tile often overlaps several region types. Each DMR gets **the region type with the most bp**
(`dmr_assignment: "majority"`). Ties go to the first in promoter > exon > intron > intergenic.

The alternative, `"priority"` (the precedence of `genomation::annotateWithGeneParts`), assigns the first region
type with ≥ 1 bp overlap. With it, a tile that touches an exon by a few bp is called exonic even if it is
mostly intronic. Switching from priority to majority changed 5–13 % of DMRs, mainly:

| N to A | 1,000 bp, priority → majority | 300 bp, priority → majority |
|---|---|---|
| promoter | 126 → 98 | 445 → 419 |
| exon | 68 → 14 | 208 → 106 |
| intron | 98 → 147 | 498 → 603 |
| intergenic | 337 → 370 | 1,259 → 1,282 |

The bp per region type are always kept in the tables, so either rule can be applied afterwards.

### Results (overview panel E)

| Region | Share of DMRs, 300 bp tiles | 1,000 bp tiles |
|---|---|---|
| intergenic | 51–53 % | 57–59 % |
| intron | 25–27 % | 23–25 % |
| promoter | 16–17 % | 16 % |
| exon | 4–5 % | 2 % |

---

## 7 Linking DMRs to genes

A DMR is linked to **every gene whose promoter or gene body it overlaps by at least 1 bp**. The search uses the
original (unmerged) intervals, sorted by start: only intervals that start between (DMR start − longest
interval) and the DMR end can overlap, and of those, the ones that end after the DMR start do.

This produces one row per DMR–gene pair (step 04) with two labels:

- **`region_dmr`**: the category of the DMR as a whole (majority rule, section 6).
- **`relation_to_gene`**: where the DMR lies relative to *this* gene (promoter, exon or intron), by the same
  majority rule. A DMR can be in the promoter of one gene and in the intron of another.

DMRs that overlap no gene or promoter get one row with the **nearest gene** and the distance to its body.

**Multiple genes per DMR:** about 11–12 % of DMRs are linked to more than one gene, mostly because the long
(5 kb) promoters of short genes reach into neighbouring genes.

**Minimum overlap (optional):** `gene_min_overlap_fraction` (default 0 = ≥ 1 bp). With 0.5, a DMR is linked
only to genes that contain at least half of it. Effect for N to A: 300 bp tiles 1,084 → 1,052 genes with DMRs
(−3 %), 1,000 bp tiles 316 → 275 (−13 %). The default was kept; the difference is small for 300 bp tiles.

---

## 8 Genes with DMRs and their overlap between comparisons

**Genes with a DMR** (overview panel C) = genes with at least one DMR in their promoter or gene body (exon or
intron), counted once per gene. Intergenic DMRs do not count, even if a gene is nearby.

| | N to A | N to R | A to R |
|---|---|---|---|
| 300 bp tiles | 1,084 | 1,030 | 1,010 |
| 1,000 bp tiles | 316 | 369 | 295 |

**The Venn diagram** (overview panel D) compares these gene sets between comparisons. Every gene appears in
exactly one region of the diagram, so the numbers inside one circle add up to that comparison's total
(N to A, 300 bp: 605 + 223 + 211 + 45 = 1,084). The circle sizes are only approximately proportional; the
numbers are exact.

Two limits of the gene-level Venn:

- A gene in an overlap has a DMR in both comparisons, but **not necessarily the same DMR**, and not
  necessarily in the same direction.
- The overlaps are 11–37× larger than expected for independent gene sets. This is **not an enrichment
  result** (see section 13.1): the comparisons share sample groups.

Section 9 replaces the gene-level overlap with a tile-level analysis that takes direction into account.

---

## 9 Methylation patterns across comparisons and replicate check

### Tile patterns

Every DMR tile is classified by the comparisons in which it is a DMR and the sign of `meth.diff`
(overview panel F):

| Pattern | Definition | Interpretation | Tiles 300 bp | Tiles 1,000 bp |
|---|---|---|---|---|
| transient | N to A, reversed in A to R, not in N to R | changes under anoxia, returns on reoxygenation | 476 | 131 |
| persistent | N to A and N to R, same sign, not in A to R | changes under anoxia, stays after reoxygenation | 524 | 148 |
| late | N to R and A to R, same sign, not in N to A | arises after reoxygenation | 576 | 163 |
| progressive | N to A and A to R, same sign | continues to change | 15 | 4 |
| N to A only | | | 1,377 | 341 |
| N to R only | | | 1,212 | 434 |
| A to R only | | | 1,070 | 297 |
| other | any other combination | | 18 | 5 |

**Tiles are not genes.** A tile is one methylKit window (300 or 1,000 bp) that is a DMR. The pattern counts and
the UpSet plot count tiles, the Venn diagram and panel C count genes. For N to A at 300 bp: 2,410 DMR tiles, of
which 1,377 are DMRs only in N to A; 1,151 tiles overlap a gene or promoter (1,259 are intergenic), and these hit
1,084 genes (928 genes carry one tile, the rest 2–6; one tile can also hit several genes, 1,295 tile–gene pairs).

Almost all tiles shared between N to A and A to R change in **opposite** directions (494 of 509 at 300 bp),
and almost all tiles shared between N to A and N to R in the **same** direction (552 of 557). This structure is
invisible in the gene Venn.

Genes get the pattern of their linked tiles; `main_pattern` is the most frequent one (`mixed` on a tie). At
300 bp: 155 transient, 171 persistent, 210 late genes; 164 genes are mixed.

### Replicate check

Each two-comparison pattern means that **one group differs from the other two**:

| Pattern | Shared group | Compared with |
|---|---|---|
| transient | A | N + R |
| persistent | N | A + R |
| late | R | N + A |

The same pattern can therefore arise from a real effect in that group **or from one unusual sample in it**
(section 13.1). To tell these apart, the mean methylation of each tile was computed **per sample** from the
per-sample CpG bedGraphs (step 08a: all 6,791 tiles have CpGs; median 6 CpGs per 300 bp tile, 13 per 1 kb tile, CpGs with ≥ 3 reads).
For each tile:

- **effect** = mean of the shared group − mean of the other two groups, signed so that positive = the
  expected direction;
- **all replicates consistent** = all 4 replicates of the shared group lie on the expected side;
- **one-sample driven** = after removing the most extreme replicate, less than half of the effect remains.

| Pattern | All replicates consistent, 300 bp | 1,000 bp | One-sample driven, 300 bp | 1,000 bp |
|---|---|---|---|---|
| transient | 56 % | 60 % | 17 % | 11 % |
| persistent | 64 % | 59 % | 12 % | 14 % |
| late | 63 % | 67 % | 13 % | 11 % |

So **about 60 %** of the multi-comparison tiles are supported by all four replicates of the shared group, and
**11–17 % are carried mainly by a single sample**. The robust subset (`all_replicates_consistent`
in `tile_patterns_<tiles>.tsv`) is the one to use for biological statements.

Notes on the check:

- "All 4 consistent" is strict: with real but modest effects and n = 4, one replicate can fall on the wrong
  side by chance. 3 of 4 is common (e.g. 153 of 476 transient tiles at 300 bp).
- The per-sample tile value is **coverage-weighted** (methylated / all reads of the tile's CpGs with ≥ 3 reads),
  as in methylKit; methylKit additionally removed CpGs above the 99.9th coverage percentile, so the two can
  differ slightly.

---

## 10 DMRs and differentially expressed genes

- **DEGs**: padj ≤ 0.05 and |log2FC| ≥ log2(1.3), as in the RNA-seq pipeline: 1,265 (N to A), 580 (N to R),
  462 (A to R).
- **Gene sets**: genes with a DMR in promoter, exon or intron; separately genes with a promoter DMR.
- **Background**: all genes tested by DESeq2 (padj not NA).
- **Test**: one-sided Fisher's exact test for enrichment of DEGs among genes with DMRs.

| Comparison (300 bp) | Genes with DMR (tested) | DEGs | Overlap (expected) | Promoter overlap (expected) |
|---|---|---|---|---|
| N to A | 1,084 (941) | 1,265 | 20 (32.1) | 4 (11.6) |
| N to R | 1,030 (877) | 580 | 10 (14.0) | 2 (4.7) |
| A to R | 1,010 (882) | 462 | 3 (10.8) | 0 (3.7) |

**There is no enrichment** of DEGs among genes with DMRs (p ≥ 0.67); all overlaps are at or below the expected
number (odds ratios 0.27–0.90). The same holds for 1,000 bp tiles (overlaps 3 / 4 / 1).

The direction of each DMR–DEG pair is classified as **inverse** (hyper & down, or hypo & up; consistent with
methylation repressing expression) or **same direction**.

---

## 11 Candidate genes, staircase plots and heatmap

**Promoter DMR + DEG genes** (step 07), with SwissProt, KEGG, GO and InterPro annotation:

| Gene | Symbol | Comparison | Methylation / expression |
|---|---|---|---|
| ccar_ua05-g5416 | EFC12 | N to A | hyper / down |
| ccar_ua09-g8994 | CSR2B (KAT14) | N to A | hyper / down |
| ccar_ub21-g42230 | S35F2 | N to A | hyper / down |
| ccar_ub20-g41546 | CHST3 | N to A | hypo / up |
| ccar_ua10-g9933 | none (transposase domains) | N to R | hyper / down |
| ccar_ub02-g24872 | HES6 | A to R | hyper / down |
| ccar_ub22-g43226 | K1C18 | N to R | hyper / up (same direction) |

Six of the seven show the inverse pattern; these six are shown as **CpG staircase plots** (step 08): %
methylation per CpG averaged per condition, next to TMM-normalised expression with Tukey HSD tests.

The **heatmap** (step 09) shows z-scored TMM expression of all genes with a DMR (promoter, exon or intron) that
are DEGs: 32 genes (300 bp) and 8 genes (1,000 bp). Sample labels are coloured by sex.

---

## 12 Figures

- Style: seaborn `whitegrid`, `paper` context, **8 pt Calibri**, sizes in cm, blue-grey palette for
  methylation, green for RNA/DEGs; saved as SVG (editable text) and PNG (350 dpi).
- Calibri is read from the Windows font folder. In the SVG files, text is stored as text with the font name,
  so the viewer supplies the font; on a computer without Calibri a similar font is substituted.
- **Overview pages** (`results/00_plot_overview/overview_<tiles>.svg`, one per tile size, A4 minus 2.5 cm
  margins = 16 × 24.7 cm):

| Panel | Content | Source step |
|---|---|---|
| A | gene length of all genes (green) and genes with DMRs, GMM components and split | 01 + 06 |
| B | number of genes per promoter rule | 02 |
| C | genes with DMRs per comparison | 06 |
| D | Venn of genes with DMRs between comparisons | 06 |
| E | DMRs per region type, three bars per region (one per comparison), n and % | 03 |
| F | UpSet plot of DMR tiles per combination of comparisons, with pattern names and replicate support | 10 |

**Panel F, colours.** Each bar is one combination of comparisons (dots below). In a two-comparison bar one group
differs from the other two; this *shared group* is given in brackets (transient: A, persistent: N, late: R).
Dark = all 4 fish of the shared group lie on the expected side of the other two groups' mean; light = 3 or fewer
do (the pattern may be carried by one or two fish); pale = the directions do not fit the named pattern (e.g.
progressive). Grey bars (DMR in one comparison, or in all three) are not checked, because no single group is
shared.

**Panel A, y-axis.** All genes (45,667) and genes with DMRs (2,336 at 300 bp, union of the three comparisons)
differ 20-fold in number, so counts would hide the DMR genes. Each histogram is therefore shown as **% of its own
genes per log10 bin** (each sums to 100 %), which compares the shapes directly; n is in the legend. The GMM
densities are converted to the same unit (weight × normal density × bin width × 100). Genes with DMRs are longer
than average (median 10.9 vs 7.0 kb), as expected because a longer gene offers more sequence for a DMR to fall
into. Background = all annotated genes (DMRs are called genome-wide, independent of expression); the step 06
manuscript panel G instead uses genes tested by DESeq2 (median 8.9 kb).

---

## 13 What to be careful about when interpreting the results

### 13.1 The three comparisons are not independent

N to A and N to R share the N samples; N to A and A to R share the A samples; N to R and A to R share the R
samples. If one group is unusual at a tile, by biology or because of one outlier fish, that tile becomes
significant in **both** comparisons containing that group, with a characteristic sign pattern.

- **Do not report the overlap between comparisons as an enrichment.** The overlaps are 11–37× larger than for
  random gene sets (hypergeometric p < 10⁻⁷⁸), but a hypergeometric test against random genes is the wrong
  null model here; part of the overlap is produced by the shared samples alone.
- The "transient" pattern (N to A reversed in A to R) is exactly what an outlier in the A group produces;
  "persistent" what an outlier in N produces; "late" what an outlier in R produces.
- Use the replicate check (section 9): about 60 % of these tiles are supported by all four replicates of the
  shared group, and 11–17 % are driven by one sample.

### 13.2 Sex is confounded with condition

| Group | Sex |
|---|---|
| N | N1, N3, N7 male; **N2 female** |
| A | all male |
| R | **all female** |

Every difference between A and R, and most of the difference between N and R, can be a **sex difference**
rather than an effect of reoxygenation. The "late", "N to R only" and "A to R only" patterns are the ones most
at risk.

A first check: at the `late` and `N to R only` tiles, the female N2 sits close to the male N fish rather than to
the R group (median position −0.07 to −0.03 on a scale where male N = 0 and R = 1). If these DMRs were pure sex
differences, N2 would resemble R. This argues against a pure sex effect, but **it rests on a single female**
and cannot rule it out. State this limitation explicitly; reoxygenation and sex effects cannot be separated
with this design.

### 13.3 Small sample size

Four fish per condition. Per-tile statistics are sensitive to single animals (section 9), and absence of a
significant result is weak evidence of absence.

### 13.4 DMRs and expression are not linked here

Genes with DMRs are **not** enriched for DEGs; they are, if anything, slightly depleted. The seven promoter
DMR + DEG candidates are therefore individual observations, not evidence for a general methylation–expression
link. Even for the six inverse cases, the data show co-occurrence, not that methylation causes the expression
change.

### 13.5 Results depend on definitions

- **Promoter definition** (section 5): long genes get short promoters (5 % of length) and short genes long
  ones (2–5 kb). Several "promoter" DMRs lie 1–3.7 kb upstream of short genes without a 5′ UTR. With another
  promoter definition, the promoter counts and candidate genes change.
- **Short/long cut-off**: a choice (median); there is no natural boundary (section 4).
- **Majority vs priority rule** (section 6): changes the exon count by up to 80 %. Report which rule was used.
- **Tile size**: 300 bp and 1,000 bp tiles give different numbers (1 kb tiles: fewer DMRs, more intergenic,
  fewer exonic). Results that hold for both are more robust.
- **DMR → gene links**: ≥ 1 bp overlap; 11–12 % of DMRs are linked to several genes (section 7). A gene
  "with a DMR" can carry a DMR that mostly lies in a neighbouring gene's promoter.

### 13.6 Most DMRs are intergenic

51–59 % of DMRs lie outside genes and promoters. Some are on 12 small scaffolds without any annotated genes
(2–8 per file), so they are intergenic by default. Intergenic DMRs are not used in the gene-level analyses,
except for the nearest-gene column.

### 13.7 Figures

- **Venn diagrams**: circle sizes are approximate; gene overlap ≠ same DMR ≠ same direction.
- **Percentages in panel E** are per comparison (share of that comparison's DMRs), not of all DMRs.
- **Panel A (GMM)**: the two curves and the split do not show two gene classes (section 4).

### 13.8 Data provenance

- The methylKit settings (thresholds behind `p20_q05`, coverage filters, tiling) are not documented here and
  should be taken from the methylKit run.
- Gene names come from the best SwissProt blastp hit and may be paralogues; ccar_ua10-g9933 has no SwissProt or
  KEGG hit (only transposase domains).
- Per-sample tile methylation in the replicate check is an unweighted CpG mean, not methylKit's value.

---

## 14 Settings that change the results

All in `config/config.yaml`:

| Setting | Current value | Effect |
|---|---|---|
| `short_long_cutoff` | `"median"` (6,984 bp) | which genes get which promoter rule |
| `promoter.short_with_utr_bp` / `short_without_utr_bp` | 2,000 / 5,000 | promoter length of short genes |
| `promoter.long_fraction` | 0.05 | promoter length of long genes (fraction of gene length) |
| `utr_feature` | `five_prime_utr` | what counts as "has a UTR" |
| `dmr_assignment` | `"majority"` | region category of each DMR |
| `gene_min_overlap_fraction` | 0 | minimum share of a DMR in a gene to link it |
| `deg.padj_threshold` / `deg.fold_threshold` | 0.05 / 1.3 | DEG definition |

After changing a setting, re-run the workflow; Snakemake re-computes the affected steps. After changing the
figure style (`plot_style.py`), use `--forceall`, because Snakemake does not track that file.

---

## 15 Draft methods text

> Differentially methylated regions (DMRs) identified by methylKit in 300 bp and 1,000 bp tiles for the
> comparisons normoxia → anoxia, normoxia → reoxygenation and anoxia → reoxygenation were annotated using the
> *C. carassius* genome annotation v5. Gene length was defined as the genomic span of each gene, including
> introns and UTRs. Genes were classified as short (≤ median length, 6,984 bp) or long. Promoters were defined
> strand-specifically upstream of the gene start as 2,000 bp for short genes with an annotated 5′ UTR,
> 5,000 bp for short genes without one, and 5 % of the gene length for long genes. Exons were taken as the union
> of all isoforms, introns as gene bodies minus exons. For each DMR, the number of base pairs in promoters,
> exons, introns and intergenic regions was computed on merged intervals, and the DMR was assigned to the region
> type with the largest overlap. DMRs were linked to all genes whose promoter or gene body they overlapped by at
> least 1 bp. To compare comparisons, each DMR tile was classified by the comparisons in which it was
> significant and the direction of the methylation difference (transient: changed from normoxia to anoxia and
> reversed from anoxia to reoxygenation; persistent: changed from normoxia to both anoxia and reoxygenation;
> late: changed from both normoxia and anoxia to reoxygenation). Because these patterns can arise from a single
> divergent sample in the shared group, per-sample mean methylation of each tile was computed from CpG-level
> data, and patterns were considered supported when all four replicates of the shared group deviated in the
> expected direction. Enrichment of differentially expressed genes (padj ≤ 0.05, |log2FC| ≥ log2 1.3) among
> genes with DMRs was tested with one-sided Fisher's exact tests, using all genes tested by DESeq2 as
> background.

Adapt the wording once the methylKit parameters are confirmed, and mention the sex distribution of the groups
(section 13.2) as a limitation.
