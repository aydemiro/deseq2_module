label "ggplot2"

shell:

color = "group" //* @input @description:"Variable to use for setting plotting colors." @tooltip:"Provide a column name from your sample file." @title:"PCA plot options"
shape = "" //* @input @description:"Variable to use for setting plotting shapes." @tooltip:"Optional variable provided should not have more than 6 unique values in the sample file."
label = "" //* @input @description:"Variable to use for labelling points instead of shapes. If provided, shape parameter will not be used"
shape_size = 3 //* @input
label_size = 8 //* @input
//* @style @multicolumn:{color, shape, label},{,shape_size, label_size}

'''
#! /usr/bin/env Rscript

library(ggplot2)

# load rdata file containing:
# count matrix: count_matrix
# column data (sample data): coldata
# prefix for file names: file_prefix
# a suffix for the plot title title_suffix
load("!{data}")

# pca plot vars
color = "!{color}"
label = "!{label}"
shape = "!{shape}"
shape_size = !{shape_size}
label_size = !{label_size}

title = paste0("PCA ", title_suffix)
file_name = paste0(file_prefix, "_pca.pdf")

# calculate principal components
pca = prcomp(t(count_matrix))
# calculate explained variation for each PC
percentVar = pca$sdev^2 / sum(pca$sdev^2)
percentVar = round(100*percentVar)
pcaData = pca$x
# merge PC data with phenotype data
pcaData = merge(coldata, pcaData, by="row.names")

pcaData$label = pcaData[[label]]
pcaData$shape = pcaData[[shape]]

# create a scatter plot
# if label is specified, plot label text instead of shapes
if (label != "") {
    pcaData$color = pcaData[[color]]
    pcaData$label = pcaData[[label]]
    p = ggplot(pcaData)
    p = p + geom_text(aes(x = PC1, y = PC2, color = color,
                                label=label), size=label_size)
} else if (shape != "") {
    pcaData$color = pcaData[[color]]
    pcaData$shape = pcaData[[shape]]
    p = ggplot(pcaData)
    p = p + geom_point(aes(x = PC1, y = PC2, color = color,
                                shape=shape), size = shape_size)
} else {
    pcaData$color = pcaData[[color]]
    p = p + geom_point(size = shape_size, aes(x = PC1, y = PC2,
                                                color = color))
}
# add axis labels
p = p +
xlab(paste0("PC1: ", percentVar[1], "% variance")) +
ylab(paste0("PC2: ", percentVar[2], "% variance")) +
coord_fixed() +
ggtitle(title) +
theme(plot.title = element_text(size = 12, hjust = 0.5))
# create plot pdf
pdf(paste0(file_name))
print(p)
dev.off()

# versions

r.version <- strsplit(version[["version.string"]], " ")[[1]][3]
package.version <- as.character(packageVersion("ggplot2"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "r-ggplot2", package.version)
    ),
"versions.yml")

file.copy(".command.sh", paste0(file_prefix, ".pca.command.sh"))
'''
