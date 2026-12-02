
# load methylkit library
library(methylKit)


# set working directory
setwd("/cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/per_site/RvsN")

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


# read the files into the methylkit object, keep sites with minimum 5 reads coverage
RvsN.obj = methRead(
  RvsN.file.list,
  sample.id = list("R7", "R3", "R8", "R2", "N1", "N2", "N3", "N7"),
  assembly = "ccar1",
  treatment = c(1, 1, 1, 1, 0, 0, 0, 0),
  context = "CpG",
  mincov = 5
)

saveRDS(
  RvsN.obj,
  file = "01_methylRawList_mincov5.RvsN.rds",
  compress = FALSE
)

# filter high and low coverage sites
RvsN.filtered.obj = filterByCoverage(
  RvsN.obj,
  lo.count = 5,
  lo.perc = NULL,
  hi.count = NULL,
  hi.perc = 99.9
)

# free RAM from raw object
rm(RvsN.obj)
gc()

saveRDS(
 RvsN.filtered.obj,
  file = "02_filtered_methylRawList.RvsN.rds",
  compress = FALSE
)

# unite samples, requiring site to be present in at least 3 of 4 samples per group
RvsN.meth = unite(RvsN.filtered.obj, destrand = TRUE, min.per.group = 3L)

# free RAM from filtered object
rm(RvsN.filtered.obj)
gc()

saveRDS(
  RvsN.meth,
  file = "03_methylBase_united.RvsN.rds",
  compress = FALSE
)

print("Converting united object to disk-backed methylBaseDB")

db_folder = "methylDB_RvsN"
RvsN.methDB = makeMethylDB(RvsN.meth, dbdir = db_folder)

# free RAM from the massive in-memory united object before differential calculation
rm(RvsN.meth)
gc()

print("Calculating methylation difference per site in chunks")

RvsN.Diff = calculateDiffMeth(
  RvsN.methDB,
  chunk.size = 1e5,
  mc.cores = 4,        # adjust to match SLURM --cpus-per-task (keep <= 4-8 to save RAM)
  save.db = TRUE,
  dbdir = db_folder
)

print("Finished calculating difference")

# Note: RvsN.Diff is now a methylDiffDB object pointing to files in 'methylDB_RvsN'.
# Saving this RDS saves the lightweight pointer, while the data stays on disk.
saveRDS(
  RvsN.Diff,
  file = "04_sites_diff.RvsN.rds",
  compress = FALSE
)

print("Get all significantly methylated bases")

RvsN.Diff20p = getMethylDiff(
  RvsN.Diff,
  difference = 20,
  qvalue = 0.05,
  chunk.size = 1e5,
  save.db = TRUE,
  dbdir = db_folder
)

saveRDS(
  RvsN.Diff20p,
  file = "05_significant_sites.RvsN.rds",
  compress = FALSE
)

# write results to a table (.txt)
write.table(
  getData(RvsN.Diff20p),
  file = "RvsN_p20_q05_sites.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

print("Finished extracting diff methylated bases")

warnings()
