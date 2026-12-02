
# set working directory
setwd("/cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/tiles_1000bp/RvsN")

# load methylkit library
library(methylKit)


# make a list of the files for A and N samples
RvsN.file.list = list(
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R7_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R3_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R8_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/24R2_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N1_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N2_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N3_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N7_CpG.methylKit")

# read the files into the methylkit object, keep sites with minimum 3 reads coverage
RvsN_lowCov.obj = methRead(RvsN.file.list,
           sample.id = list("R7","R3","R8","R2","N1","N2","N3","N7"),
           assembly="ccar1",
           treatment=c(1,1,1,1,0,0,0,0),
           context="CpG",
           mincov = 3
           )

# save object
saveRDS(
  RvsN_lowCov.obj,
  file = "01_methylRawList_mincov3.RvsN.rds",
  compress = FALSE
)

# filter high and low coverage sites (low already done)
RvsN.lowCovfiltered.obj = filterByCoverage(RvsN_lowCov.obj, lo.count = 3, lo.perc = NULL,
                                      hi.count = NULL, hi.perc = 99.9)
saveRDS(
  RvsN.lowCovfiltered.obj,
  file = "02_lowCovfiltered_methylRawList.RvsN.rds",
  compress = FALSE
)

# use sliding window to make regions, minimum 5 bases per DMR

RvsN.tiles = tileMethylCounts(RvsN.lowCovfiltered.obj, win.size = 1000, step.size = 1000, cov.bases = 5)

# save object
saveRDS(
  RvsN.tiles,
  file = "03_tiles1000bp.RvsN.rds",
  compress = FALSE
)



# unite samples, requiring tile to be present in at least 3 of 4 samples per group

RvsN.tiles.meth = unite(RvsN.tiles, destrand = TRUE, min.per.group = 3L)

saveRDS(
  RvsN.tiles.meth,
  file = "04_methylBase_tiles1000bp_united.RvsN.rds",
  compress = FALSE
)


# calculate methylation differences per tile
print("Caclulating methylation difference per tile")

RvsN.tiles.Diff = calculateDiffMeth(RvsN.tiles.meth)


print("Finished calculating difference")

print("Saving object")

saveRDS(
  RvsN.tiles.Diff,
  file = "05_tiles1000bp_diff.RvsN.rds",
  compress = FALSE
)

print("Saved object")


# extract DMRs with minimum 20% difference between groups and adjusted pvalue (q) below 0.05

print("Get all methylated bases")
RvsN.tilesDiff20p = getMethylDiff(RvsN.tiles.Diff, difference = 20, qvalue = 0.05)

print("Saving all diff")

saveRDS(
  RvsN.tilesDiff20p,
  file = "06_all_tiles1000bp_diff.RvsN.rds",
  compress = FALSE
)

# write results to a table (.txt)

write.table(
  getData(RvsN.tilesDiff20p),
  file = "RvsN_p20_q05_tiles1000bp_DMRs.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

print("Finished extracting differentially methylated regions")

# print any warnings
warnings()
