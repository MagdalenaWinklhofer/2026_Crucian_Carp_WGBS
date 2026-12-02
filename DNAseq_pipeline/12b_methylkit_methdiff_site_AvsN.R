
# load methylkit library
library(methylKit)


# set working directory
setwd("/cluster/work/users/sjannies/bismark_alignment/methyldackel/methylkit/per_site/AvsN")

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


# read the files into the methylkit object, keep sites with minimum 5 reads coverage
AvsN.obj = methRead(
  AvsN.file.list,
  sample.id = list("A1", "A2", "A4", "A7", "N1", "N2", "N3", "N7"),
  assembly = "ccar1",
  treatment = c(1, 1, 1, 1, 0, 0, 0, 0),
  context = "CpG",
  mincov = 5
)

saveRDS(
  AvsN.obj,
  file = "01_methylRawList_mincov5.AvsN.rds",
  compress = FALSE
)

# filter high and low coverage sites
AvsN.filtered.obj = filterByCoverage(
  AvsN.obj,
  lo.count = 5,
  lo.perc = NULL,
  hi.count = NULL,
  hi.perc = 99.9
)

# free RAM from raw object
rm(AvsN.obj)
gc()

saveRDS(
 AvsN.filtered.obj,
  file = "02_filtered_methylRawList.AvsN.rds",
  compress = FALSE
)

# unite samples, requiring site to be present in at least 3 of 4 samples per group
AvsN.meth = unite(AvsN.filtered.obj, destrand = TRUE, min.per.group = 3L)

# free RAM from filtered object
rm(AvsN.filtered.obj)
gc()

saveRDS(
  AvsN.meth,
  file = "03_methylBase_united.AvsN.rds",
  compress = FALSE
)

print("Converting united object to disk-backed methylBaseDB")

db_folder = "methylDB_AvsN"
AvsN.methDB = makeMethylDB(AvsN.meth, dbdir = db_folder)

# free RAM from the massive in-memory united object before differential calculation
rm(AvsN.meth)
gc()

print("Calculating methylation difference per site in chunks")

AvsN.Diff = calculateDiffMeth(
  AvsN.methDB,
  chunk.size = 1e5,
  mc.cores = 4,        # adjust to match SLURM --cpus-per-task (keep <= 4-8 to save RAM)
  save.db = TRUE,
  dbdir = db_folder
)

print("Finished calculating difference")

# Note: AvsN.Diff is now a methylDiffDB object pointing to files in 'methylDB_AvsN'.
# Saving this RDS saves the lightweight pointer, while the data stays on disk.
saveRDS(
  AvsN.Diff,
  file = "04_sites_diff.AvsN.rds",
  compress = FALSE
)

print("Get all significantly methylated bases")

AvsN.Diff20p = getMethylDiff(
  AvsN.Diff,
  difference = 20,
  qvalue = 0.05,
  chunk.size = 1e5,
  save.db = TRUE,
  dbdir = db_folder
)

saveRDS(
  AvsN.Diff20p,
  file = "05_significant_sites.AvsN.rds",
  compress = FALSE
)

# write results to a table (.txt)
write.table(
  getData(AvsN.Diff20p),
  file = "AvsN_p20_q05_sites.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

print("Finished extracting diff methylated bases")

warnings()
