label "deseq2"

shell:

'''
#! /usr/bin/env Rscript

library(DESeq2)

# load data from Ruvseq process containing:
# raw counts: cts
# sample data with potential batches added: coldata
# design formula with all batches: design
# list of all batch columns known_batch_list
load("!{ruv}")

# create dds object
dds = DESeqDataSetFromMatrix(countData = cts, colData = coldata,
                             design = design)
dds = DESeq(dds)

# save sample data updated with sizeFactor
sf = colData(dds)
sf$sizeFactorMult = 1/sf$sizeFactor
write.table(sf[, c("sample_name", "sizeFactor", "sizeFactorMult")],
            sep=",", "size_factors.csv",
            row.names=FALSE, quote=FALSE)

write.table(sf,
            sep=",", "coldata.csv",
            row.names=FALSE, quote=FALSE)

# check if external size_factor are in the coldata
# recalculate normalization if external size factor data is provided
if ("size_factor" %in% colnames(colData(dds))) {
  colData(dds)$sizeFactor = colData(dds)$size_factor
  dds = DESeq(dds)
}

# save dds object
saveRDS(dds, "dds.RDS")

# save raw counts, normalized counts and zscores
write.csv(counts(dds), "gene_counts.csv")
write.csv(assay(normTransform(dds)), "normalized_gene_counts.csv")

# save data for batch removal process by limma
#  get variance stabilized count matrix
rld = rlog(dds)
mat = assay(rld)
save(mat, coldata, known_batch_list, file="dds.RData")

# versions

r.version = strsplit(version[["version.string"]], " ")[[1]][3]
package.version = as.character(packageVersion("DESeq2"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "bioconductor-deseq2", package.version)
    ),
"versions.yml")

file.copy(".command.sh", "!{task.process}.command.sh")

'''
