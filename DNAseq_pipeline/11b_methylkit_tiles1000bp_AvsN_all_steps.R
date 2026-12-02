
# set working directory
setwd("/cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/tiles_1000bp/AvsN")

# load methylkit library
library(methylKit)



# make a list of the files for A and N samples
AvsN.file.list = list(
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A1_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A2_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A4_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/A7_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N1_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N2_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N3_CpG.methylKit",
"/cluster/projects/nn8014k/sjannies/wgbs/methylkit/N7_CpG.methylKit")

# read the files into the methylkit object, keep sites with minimum 3 reads coverage
AvsN_lowCov.obj = methRead(AvsN.file.list,
           sample.id = list("A1","A2","A4","A7","N1","N2","N3","N7"),
           assembly="ccar1",
           treatment=c(1,1,1,1,0,0,0,0),
           context="CpG",
           mincov = 3
           )

# save object
saveRDS(
  AvsN_lowCov.obj,
  file = "01_methylRawList_mincov3.AvsN.rds",
  compress = FALSE
)

# filter high and low coverage sites (low already done)
AvsN.lowCovfiltered.obj = filterByCoverage(AvsN_lowCov.obj, lo.count = 3, lo.perc = NULL,
                                      hi.count = NULL, hi.perc = 99.9)
saveRDS(
  AvsN.lowCovfiltered.obj,
  file = "02_lowCovfiltered_methylRawList.AvsN.rds",
  compress = FALSE
)

# use sliding window to make regions, minimum 5 bases per DMR

AvsN.tiles = tileMethylCounts(AvsN.lowCovfiltered.obj, win.size = 1000, step.size = 1000, cov.bases = 5)

# save object
saveRDS(
  AvsN.tiles,
  file = "03_tiles1000bp.AvsN.rds",
  compress = FALSE
)



# unite samples, requiring tile to be present in at least 3 of 4 samples per group

AvsN.tiles.meth = unite(AvsN.tiles, destrand = TRUE, min.per.group = 3L)

saveRDS(
  AvsN.tiles.meth,
  file = "04_methylBase_tiles1000bp_united.AvsN.rds",
  compress = FALSE
)

# calculate methylation differences per tile
print("Caclulating methylation difference per tile")

AvsN.tiles.Diff = calculateDiffMeth(AvsN.tiles.meth)


print("Finished calculating difference")

print("Saving object")

saveRDS(
  AvsN.tiles.Diff,
  file = "05_tiles1000bp_diff.AvsN.rds",
  compress = FALSE
)

print("Saved object")


# extract DMRs with minimum 20% difference between groups and adjusted pvalue (q) below 0.05

print("Get all methylated bases")
AvsN.tilesDiff20p = getMethylDiff(AvsN.tiles.Diff, difference = 20, qvalue = 0.05)

print("Saving all diff")

saveRDS(
  AvsN.tilesDiff20p,
  file = "06_all_tiles1000bp_diff.AvsN.rds",
  compress = FALSE
)

# write results to a table (.txt)

write.table(
  getData(AvsN.tilesDiff20p),
  file = "AvsN_p20_q05_tiles1000bp_DMRs.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

print("Finished extracting differentially methylated regions")

# print any warnings
warnings()
