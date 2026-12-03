# Materials and methods: annotation and integration of differentially methylated regions

Methods of the Snakemake workflow `DNAseq_pipeline/13_methylkit`. Read processing, alignment, methylation
calling and the methylKit analysis are described in the preceding sections of the paper. Text in
[square brackets] must be completed or checked before submission (see the list at the end).

## Input data and software

The workflow started from the methylKit results of three comparisons: normoxia to anoxia (N to A), normoxia to
reoxygenation (N to R) and anoxia to reoxygenation (A to R). In each comparison the later condition was the
treatment group, so that the methylation difference (`meth.diff`) is the later minus the earlier condition;
positive values are called hypermethylation and negative values hypomethylation. Differentially methylated
regions (DMRs) were non-overlapping tiles of 300 bp and, separately, 1,000 bp with an absolute methylation
difference of at least 20 percentage points and q ≤ 0.05; both tile sizes were analysed separately throughout.
Single CpGs passing the same thresholds were used for the CpG plots of candidate genes. Further inputs were the
per-sample CpG tables (methylated and unmethylated reads per CpG, both strands merged), per-condition CpG tables
obtained by summing the read counts of the four fish of each condition, the *C. carassius* genome annotation
v5 (45,667 genes, 82,557 transcripts), and the DESeq2 results and gene count matrix of the RNA-seq analysis
[reference to the RNA-seq methods].

All analyses were run as a Snakemake v9.27.2 workflow in Python 3.13 with pandas 3.1, NumPy 2.5 and SciPy 1.18.
The code is available at [https://github.com/MagdalenaWinklhofer/2026_Crucian_Carp_WGBS].

## Genomic annotation of DMRs

Gene coordinates were the genomic span of the gene feature, which includes all isoforms, introns and
untranslated regions; the gene start was the start of the most upstream transcript.

**Region types.** The promoter of every gene was defined as the 5,000 bp immediately upstream of the gene start,
taking the strand into account (upstream of the start coordinate for genes on the plus strand, downstream of
the end coordinate for genes on the minus strand), and truncated at the scaffold start where necessary. Exons
were the union of the exons of all isoforms (untranslated exons included), introns the gene body minus exons,
and intergenic sequence everything outside gene bodies and promoters. For each region type, overlapping
intervals of all genes on both strands were merged, and the number of base pairs of each DMR in promoters,
exons, introns and intergenic sequence was computed. Each DMR was assigned to the region type containing the
largest number of its base pairs; ties were resolved in the order promoter > exon > intron > intergenic. All
coordinates were converted to a common convention (methylKit tiles and the annotation are 1-based and closed).

**Linking DMRs to genes.** A DMR was linked to every gene whose promoter or gene body it overlapped by at least
1 bp, so that one DMR could be linked to several genes. For each DMR–gene pair, the position relative to that
gene (promoter, exon or intron) was determined with the same majority rule. DMRs that did not overlap any gene
or promoter were classified as intergenic and were not used in gene-level analyses. A gene was counted as a
gene with a DMR if at least one DMR lay in its promoter, an exon or an intron; it was counted as a gene with a
promoter DMR if at least one DMR lay in its promoter. For the hyper-/hypomethylation summary, each gene was
counted once per comparison as carrying only hypermethylated DMRs, only hypomethylated DMRs, or both.

## Methylation patterns across comparisons and replicate check

Each DMR tile was classified by the comparisons in which it was significant and by the sign of its methylation
difference: transient (DMR in N to A and in A to R with opposite signs, not in N to R), persistent (N to A and
N to R with the same sign, not in A to R), late (N to R and A to R with the same sign, not in N to A),
progressive (N to A and A to R with the same sign), significant in a single comparison, or other combinations.

Because the three comparisons share sample groups, a two-comparison pattern indicates that one group differs
from the other two: the anoxia group for transient, the normoxia group for persistent, and the reoxygenation
group for late tiles. Such a pattern can also be produced by a single divergent fish in that group. To assess
this, the methylation of every DMR tile was computed for each fish from the per-sample CpG tables as
100 × the sum of methylated reads / the sum of all reads over the CpGs in the tile, using CpGs with at least 3
reads. For each tile of the three two-comparison patterns, the deviation of each fish of the shared group from
the mean of the eight fish of the other two groups was calculated and signed so that positive values point in
the direction expected from the methylKit result. A tile was considered supported by all replicates when all
four fish of the shared group deviated in the expected direction. The effect was the mean of these four
deviations; a tile was considered driven by a single sample when the mean deviation after removing the fish with
the largest deviation was less than half of the effect.

Because sex is confounded with condition (normoxia: three males and one female, N2; anoxia: all male;
reoxygenation: all female), the position of N2 was examined at late and N-to-R-only tiles as
(N2 − mean of the three male normoxia fish) / (mean of the reoxygenation fish − mean of the three male normoxia
fish), using tiles where the two means differed by at least 5 percentage points; a value of 0 indicates that N2
resembles the male normoxia fish, a value of 1 that it resembles the (female) reoxygenation fish. The median over
tiles is reported.

## Integration with gene expression

DESeq2 log2 fold changes were oriented from the earlier to the later condition of each comparison.
Differentially expressed genes (DEGs) were defined as genes with an adjusted P ≤ 0.05 and
|log2 fold change| ≥ log2(1.3); genes with a missing adjusted P value were excluded. For each comparison and
tile size, enrichment of DEGs among genes with a DMR, and separately among genes with a promoter DMR, was tested
with a one-sided Fisher's exact test (alternative: greater), using all genes tested by DESeq2 as the background;
the expected overlap was computed as (genes with a DMR × DEGs) / background genes. Each DMR–DEG pair (a DMR and a
DEG linked to it in the same comparison) was classified as inverse (hypermethylation and lower expression, or
hypomethylation and higher expression) or same direction. Genes with an inverse promoter DMR–DEG pair were
selected as candidate genes and annotated with the best SwissProt BLASTP hit, KEGG orthology, Gene Ontology terms
transferred from the SwissProt hit, and InterProScan domains [references and versions of the annotation tools].

For expression plots, counts were normalised with the trimmed mean of M-values (TMM) method (conorm v1.2.0),
after removing genes with fewer than 50 reads summed over all samples. For the candidate genes, normalised
expression was expressed relative to the mean of the normoxia group, and differences between conditions were
tested per gene with Tukey's honestly significant difference test (SciPy `tukey_hsd`); P ≤ 0.0455 (2σ) and
P ≤ 0.0027 (3σ) are marked.

## Figures

Figures were drawn with matplotlib v3.11 and seaborn v0.13 (whitegrid style, 8 pt Calibri, sizes in cm), saved
as SVG and PNG (400 dpi), and assembled into the overview figure as vector graphics; the overview PNG was
rendered with CairoSVG v2.9. All panels of the overview figure show 300 bp tiles; the same panels can be
produced for 1,000 bp tiles.

**Overview figure.** (A) Gene length distribution of all annotated genes (log10 scale, with the median).
(B) Number of genes with and without an annotated 5′ untranslated region, each with a 5,000 bp promoter.
(C) Number of DMR tiles per comparison and number of genes they are linked to. (D) Number of genes with a given
number of DMRs. (E) Venn diagram of genes with a DMR in the three comparisons (matplotlib-venn v1.1).
(F) Gene length of all genes and of genes with a DMR, each shown as the percentage of its own genes per log10
length bin. (G) DMRs per region type (promoter, exon, intron, intergenic) with counts and percentages.
(H) UpSet plot of DMR tiles per combination of comparisons; bars of the transient, persistent and late patterns
are divided into tiles supported by all four fish of the shared group, tiles supported by three or fewer, and
tiles whose direction does not fit the pattern. (I) Venn diagrams of genes with a DMR (anywhere in the gene, and
in the promoter) and DEGs. (J) Genes with only hypermethylated, only hypomethylated, or both kinds of DMRs.
(K) Methylation difference versus log2 fold change for all DMR–DEG pairs, marked by the position of the DMR in
the gene; inverse promoter genes are labelled. Panels counting DMR tiles and panels counting genes are shown on
differently tinted backgrounds.

**Expression heatmaps.** Genes with a DMR and a DEG in the same comparison were pooled over the three
comparisons. Their TMM-normalised expression was z-scored per gene across the twelve samples, and genes were
clustered (seaborn `clustermap`; hierarchical clustering with average linkage and Euclidean distance); samples
are shown in a fixed order grouped by condition.
Two heatmaps were drawn: one for DMRs in the promoter, an exon or an intron, and one for promoter DMRs only.
Row annotations give the comparison in which the gene was found and, in the promoter heatmap, whether
methylation and expression changed inversely, in the same direction, or inconsistently across the gene's
promoter DMRs or comparisons. Sample labels are coloured by sex.

**CpG plots of candidate genes.** For each candidate gene (inverse promoter DMR–DEG pair), all CpGs within its
promoter DMR tiles (both tile sizes) were plotted against their distance from the transcription start site in
gene orientation, with the DMR tiles shown as a track above. Methylation per CpG and condition was calculated
as 100 × methylated reads / all reads, with the reads of the four fish of a condition summed. A CpG was shown
if both conditions of at least one comparison had at least 10 summed reads. CpGs that were significant in the
single-CpG methylKit analysis (|methylation difference| ≥ 20 percentage points, q ≤ 0.05) of the comparison in
which the gene was identified are drawn in full colour, all others faintly. A track below gives the read
coverage per CpG as the mean number of reads per fish in each condition. Next to each gene, TMM-normalised
expression relative to the normoxia mean is shown as the mean with a 95 % bootstrap confidence interval and the
individual fish; differences between conditions were tested with Tukey's HSD test (see above).

---

## To complete or check before submission

- **RNA-seq reference**: cite the section describing DESeq2 and the count matrix.
- **Annotation tools**: references and versions for the SwissProt BLASTP search, KEGG assignment and
  InterProScan (these come from the RNA-seq / annotation work).
- **N2 check**: this calculation was done outside the Snakemake workflow; add it to the workflow if it is
  reported in the paper.
