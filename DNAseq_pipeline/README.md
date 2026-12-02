# WGBS: DNA methylation pipeline

Whole-genome bisulphite sequencing of crucian carp, 12 samples: normoxia (N1, N2, N3, N7), anoxia (A1, A2, A4,
A7) and reoxygenation (24R2, 24R3, 24R7, 24R8). Comparisons: N to A (`AvsN`), N to R (`RvsN`), A to R (`RvsA`).

Steps 01–12 ran on SAGA as SLURM jobs (Bismark → dupsifter → MethylDackel → methylKit). Step 13 runs locally
(Snakemake) and connects the DMRs with genes and with the RNA-seq results in `../RNAseq_pipeline`.

The earlier workflow (bwameth + MethylScore, notebooks 6–14) was replaced by this one on 2026-12-02. It is kept in
the old repository `MagdalenaWinklhofer/WholeGenomeBisulphiteSequencing` (last commit 8ccc7c1). Its lab-notebook
README covers raw data storage, merging, FastQC/trimming checks and the bwameth mapping rates.

## Raw data

Three sequencing runs per
sample (test run `230526_A01447.A`, full runs `230901_A01447.A` and `240216_A01447.B`) are concatenated in step 01.

## Steps

Array jobs read the sample names from `samples.list` (12 samples) or the comparisons from `contrasts.list`
(AvsN, RvsA, RvsN). Genome: `ccar_genome_v1_262scaffolds.fasta`.

| Step | Script(s) | Tool | What it does |
|---|---|---|---|
| 01 | `01_concatenate_fastq.slurm` | `cat` | concatenate the three sequencing runs per sample (R1, R2) |
| 02 | `02_quality_trimming_array.slurm` | Trim Galore | `--paired --quality 20 --length 20`, clip 10 bp at the 5′ and 3′ end of R1 and R2, FastQC afterwards |
| 03a | `03a_bismark_index.slurm` | Bismark + Bowtie2 2.5.4 | bisulphite genome index |
| 03b | `03b_bismark_alignment_array.slurm` | Bismark + Bowtie2 | alignment, `--non_directional --local` |
| 04a | `04a_samtools_nsort_array.slurm` | SAMtools 1.23.1 | sort by read name |
| 04b | `04b_dupsifter_array.slurm` | dupsifter | remove PCR duplicates |
| 05a | `05a_samtools_csort_array.slurm` | SAMtools | sort by coordinate + index |
| 05b | `05b_samtools_stats_array.slurm` | SAMtools | `flagstat`, `stats`, `idxstats` |
| 06 | `06_methyldackel_mbias_array.slurm` | MethylDackel | M-bias per context (CpG, CHG, CHH) |
| 07a | `07a_methyldackel_bismark_array.slurm` | MethylDackel | methylation calls per sample and context (bedGraph) |
| 07b–d | `07b_bismark_dedup_methylation_stats.slurm`, `07c_…coveragestats_array.slurm`, `07d_coveragestats_combined_array.slurm` | awk | methylation and coverage summaries per sample and context, combined tables |
| 08a | `08a_methyldackel_merge_array.slurm` | MethylDackel | `mergeContext`: merge the two strands of each CpG (`<sample>_mergedCpG.bedGraph`) |
| 08b–c | `08b_merged_coveragestats_array.slurm`, `08c_merged_coveragestats_combined_array.slurm` | awk | coverage summaries of the merged CpG files |
| 09 | `09_methyldackel_methylkit_array.slurm` | MethylDackel | `extract --methylKit`: input files for methylKit (`<sample>_CpG.methylKit`) |
| 10 | `10a_methylkit_tiles300bp_array.slurm` + `10b_…_{AvsN,RvsA,RvsN}_all_steps.R` | methylKit (R 4.6.1, Bioconductor 3.23) | 300 bp tiles: `mincov 3`, coverage filter ≥ 3 reads and < 99.9th percentile, `tileMethylCounts(win 300, step 300, cov.bases 5)`, `unite(destrand, min.per.group 3)`, `calculateDiffMeth`, DMR = \|difference\| ≥ 20 % and q ≤ 0.05 → `<comp>_p20_q05_tiles300bp_DMRs.txt` |
| 11 | `11a_methylkit_tiles1000bp_array.slurm` + `11b_…_{AvsN,RvsA,RvsN}_all_steps.R` | methylKit | as step 10 with 1000 bp tiles → `<comp>_p20_q05_tiles1000bp_DMRs.txt` |
| 12 | `12a_methylkit_methdiff_site_array.slurm` + `12b_…_{AvsN,RvsA,RvsN}.R` | methylKit | single CpG sites, same DMR thresholds → `<comp>_p20_q05_sites.txt` |
| 13 | `13_methylkit/` | Snakemake (Python) | DMRs → genes, promoters, DEGs, expression, figures; see `13_methylkit/README.md` |

## Step 13 inputs from the cluster

Copied into `13_methylkit/data/` (not in git, ~15 GB):

- the methylKit tables of steps 10–12
- the pooled per-condition bedGraphs `{N,A,R}_pooled_mergedCpG.bedGraph`, used for the staircase plots
- `bedgraph/<sample>_mergedCpG.bedGraph`: the per-sample output of step 08a
  (`/cluster/work/users/sjannies/bismark_alignment/methyldackel/merged/`), used for the replicate check
  (step 08a of `13_methylkit`)

`13_methylkit/reference/` holds the SwissProt and GO tables used for gene names and GO terms. Where they came from
is in `13_methylkit/reference/README.md`. The RNA-seq inputs (DEGs, counts, KEGG, InterPro) are read directly
from `../RNAseq_pipeline`.
