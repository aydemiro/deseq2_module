label "r_base"

when: params.run_deseq2 == "yes"

shell:

input_delimiter = "comma" //* @dropdown @options:"comma,tab,space,custom" @description:"Delimiter for the input file."
custom_delimiter = "" //* @input
//* @style @condition:{input_delimiter="custom", custom_delimiter}

input_delimiter = task.ext.input_delimiter ?: input_delimiter
custom_delimiter = task.ext.custom_delimiter ?: custom_delimiter

input_delimiter = custom_delimiter == "" ? input_delimiter : custom_delimiter

'''
#!/usr/bin/env Rscript

samples_file = "!{samples_file}"
gene_counts_file = "!{gene_counts_file}"
input_delimiter = "!{input_delimiter}"
min_gene_count = !{min_gene_count_DE}
max_sample_drop = !{max_sample_drop_DE}

# import sample table
samples <- read.table(samples_file, header=TRUE, sep = "\t",
                      strip.white=TRUE)
# set rownames of the samples to sample names
rownames(samples) <- samples$sample_name

# set the file delimiter for the input file
if (input_delimiter == "comma") {
    sep = ","
} else if (input_delimiter == "tab") {
    sep = "\t"
} else if (input_delimiter == "space") {
    sep = ""
} else {
    sep = input_delimiter
}

# import counts from file
cts <- read.delim(gene_counts_file, row.names=NULL, header=TRUE,
                  sep=sep, check.names=FALSE)
# check and remove if any gene ID is not unique
id_column = colnames(cts)[1]

first = duplicated(cts[,id_column])
last = duplicated(cts[,id_column], fromLast=TRUE)

repeat_number = dim(cts[first | last, ])[1]
if (repeat_number > 0){
print(paste("Warning:", repeat_number, "rows have been removed from the input table because they had identical gene IDs/names to other rows."))
cts = cts[!(first | last),]
}

# set gene names as row names
rownames(cts) = cts[,id_column]

# Columns of the count table and rows of the sample table must be the
# same for DESeq. In case of there is any difference, we will use the names
# that are common in both tables.
common_names <- intersect(colnames(cts), rownames(samples))
cts <- cts[, common_names]
cts <- as.matrix(round(cts))
samples <- samples[common_names, ]

# only keep the genes that have enough reads in at least one group
samples$group <- as.factor(samples$group)
keep <- c()
for (gr in levels(samples$group)) {
  group_samples <- samples[samples$group == gr, "sample_name"]
  group_keep <- rowSums(cts[, group_samples] < min_gene_count) <= max_sample_drop
  keep <- cbind(keep, group_keep)
}
cts <- cts[rowSums(keep) > 0,]

write.csv(cts, "filtered_gene_counts.csv", quote=FALSE)
write.table(samples, "filtered_samples.tsv", sep="\t", quote=FALSE)

# versions
r.version <- strsplit(version[['version.string']], ' ')[[1]][3]

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version)
    ),
'versions.yml')

file.copy(".command.sh", "!{task.process}.command.sh")

'''
