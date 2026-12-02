
# load methylkit library
library(methylKit)


# set working directory
setwd("/cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/per_site/RvsA")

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


# read the files into the methylkit object, keep sites with minimum 5 reads coverage
RvsA.obj = methRead(
  RvsA.file.list,
  sample.id = list("R7", "R3", "R8", "R2", "A1", "A2", "A4", "A7"),
  assembly = "ccar1",
  treatment = c(1, 1, 1, 1, 0, 0, 0, 0),
  context = "CpG",
  mincov = 5
)

saveRDS(
  RvsA.obj,
  file = "01_methylRawList_mincov5.RvsA.rds",
  compress = FALSE
)

# filter high and low coverage sites
RvsA.filtered.obj = filterByCoverage(
  RvsA.obj,
  lo.count = 5,
  lo.perc = NULL,
  hi.count = NULL,
  hi.perc = 99.9
)

# free RAM from raw object
rm(RvsA.obj)
gc()

saveRDS(
 RvsA.filtered.obj,
  file = "02_filtered_methylRawList.RvsA.rds",
  compress = FALSE
)

# unite samples, requiring site to be present in at least 3 of 4 samples per group
RvsA.meth = unite(RvsA.filtered.obj, destrand = TRUE, min.per.group = 3L)

# free RAM from filtered object
rm(RvsA.filtered.obj)
gc()

saveRDS(
  RvsA.meth,
  file = "03_methylBase_united.RvsA.rds",
  compress = FALSE
)

print("Converting united object to disk-backed methylBaseDB")

db_folder = "methylDB_RvsA"
RvsA.methDB = makeMethylDB(RvsA.meth, dbdir = db_folder)

# free RAM from the massive in-memory united object before differential calculation
rm(RvsA.meth)
gc()

print("Calculating methylation difference per site in chunks")

RvsA.Diff = calculateDiffMeth(
  RvsA.methDB,
  chunk.size = 1e5,
  mc.cores = 4,        # adjust to match SLURM --cpus-per-task (keep <= 4-8 to save RAM)
  save.db = TRUE,
  dbdir = db_folder
)

print("Finished calculating difference")

# Note: RvsA.Diff is now a methylDiffDB object pointing to files in 'methylDB_RvsA'.
# Saving this RDS saves the lightweight pointer, while the data stays on disk.
saveRDS(
  RvsA.Diff,
  file = "04_sites_diff.RvsA.rds",
  compress = FALSE
)

print("Get all significantly methylated bases")

RvsA.Diff20p = getMethylDiff(
  RvsA.Diff,
  difference = 20,
  qvalue = 0.05,
  chunk.size = 1e5,
  save.db = TRUE,
  dbdir = db_folder
)

saveRDS(
  RvsA.Diff20p,
  file = "05_significant_sites.RvsA.rds",
  compress = FALSE
)

# write results to a table (.txt)
write.table(
  getData(RvsA.Diff20p),
  file = "RvsA_p20_q05_sites.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

print("Finished extracting diff methylated bases")

warnings()
