
# set working directory
setwd("/cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/tiles_1000bp/RvsA")

# load methylkit library
library(methylKit)


# make a list of the files for A and N samples
RvsA.file.list = list(
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R7_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R3_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R8_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R2_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A1_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A2_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A4_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A7_CpG.methylKit")

# read the files into the methylkit object, keep sites with minimum 3 reads coverage
RvsA_lowCov.obj = methRead(RvsA.file.list,
           sample.id = list("R7","R3","R8","R2","A1","A2","A4","A7"),
           assembly="ccar1",
           treatment=c(1,1,1,1,0,0,0,0),
           context="CpG",
           mincov = 3
           )

# save object
saveRDS(
  RvsA_lowCov.obj,
  file = "01_methylRawList_mincov3.RvsA.rds",
  compress = FALSE
)

# filter high and low coverage sites (low already done)
RvsA.lowCovfiltered.obj = filterByCoverage(RvsA_lowCov.obj, lo.count = 3, lo.perc = NULL,
                                      hi.count = NULL, hi.perc = 99.9)
saveRDS(
  RvsA.lowCovfiltered.obj,
  file = "02_lowCovfiltered_methylRawList.RvsA.rds",
  compress = FALSE
)

# use sliding window to make regions, minimum 5 bases per DMR

RvsA.tiles = tileMethylCounts(RvsA.lowCovfiltered.obj, win.size = 1000, step.size = 1000, cov.bases = 5)

# save object
saveRDS(
  RvsA.tiles,
  file = "03_tiles1000bp.RvsA.rds",
  compress = FALSE
)



# unite samples, requiring tile to be present in at least 3 of 4 samples per group

RvsA.tiles.meth = unite(RvsA.tiles, destrand = TRUE, min.per.group = 3L)

saveRDS(
  RvsA.tiles.meth,
  file = "04_methylBase_tiles1000bp_united.RvsA.rds",
  compress = FALSE
)


# calculate methylation differences per tile
print("Caclulating methylation difference per tile")

RvsA.tiles.Diff = calculateDiffMeth(RvsA.tiles.meth)


print("Finished calculating difference")

print("Saving object")

saveRDS(
  RvsA.tiles.Diff,
  file = "05_tiles1000bp_diff.RvsA.rds",
  compress = FALSE
)

print("Saved object")


# extract DMRs with minimum 20% difference between groups and adjusted pvalue (q) below 0.05

print("Get all methylated bases")
RvsA.tilesDiff20p = getMethylDiff(RvsA.tiles.Diff, difference = 20, qvalue = 0.05)

print("Saving all diff")

saveRDS(
  RvsA.tilesDiff20p,
  file = "06_all_tiles1000bp_diff.RvsA.rds",
  compress = FALSE
)

# write results to a table (.txt)

write.table(
  getData(RvsA.tilesDiff20p),
  file = "RvsA_p20_q05_tiles1000bp_DMRs.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

print("Finished extracting differentially methylated regions")

# print any warnings
warnings()
