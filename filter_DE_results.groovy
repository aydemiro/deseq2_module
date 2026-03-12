label "deseq2"

shell:

'''
#! /usr/bin/env Rscript

library("DESeq2")

data_file = "!{data}"
de_results = "!{de_results}"
# result filters
fdrCut = !{fdr_cutoff}
fcPlotCut = !{fc_plot_cutoff}

if (fcPlotCut < 1) fcPlotCut <- 1
lfcPlotCut <- log2(fcPlotCut)

# deseq results object res, and variables comp_name and coldata
# is loaded via the compdata_file
load(de_results)

# save results before filtering
write.csv(res, paste0(comp_name, ".DE.csv"))

# filter for significance
resSig <- subset(res, padj < fdrCut)

# filter for fold change
resLfcCut <- subset(res, (log2FoldChange > lfcPlotCut) | (log2FoldChange < -lfcPlotCut))

# load rdata file containing:
# count matrix: count_matrix
# column data (sample data): coldata
# a prefix for file names: file_prefix
# a suffix for the plot title title_suffix
load(data_file)

# change file prefix to comp name
file_prefix = comp_name
    
# filter count matrix to significant genes which are also passing LFC filter
count_matrix <- count_matrix[intersect(rownames(resSig), rownames(resLfcCut)), ,drop=FALSE]

# save filtered data unless all genes were filtered out
if (length(count_matrix) > 0){
    # set a new title suffix
    title_suffix = paste0(" DE genes in ", comp_name)

    file_name = paste0(file_prefix, ".filtered.RData")

    # save filtered data for de plotting
    save(count_matrix, coldata, file_prefix, title_suffix, file=file_name)
}

# versions

r.version <- strsplit(version[["version.string"]], " ")[[1]][3]
package.version <- as.character(packageVersion("DESeq2"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "bioconductor-deseq2", package.version)
    ),
"versions.yml")

file.copy(".command.sh", paste0(file_prefix, ".", "!{task.process}.command.sh"))
'''
