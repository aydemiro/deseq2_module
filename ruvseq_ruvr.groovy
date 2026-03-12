label "ruvseq"

shell:

known_batch = ""  //* @input @description:"Column(s) from the sample file to be used for batch correction, if any. Separate with comma for multiple columns."  @title:"Batch correction options"
hidden_batch_count = 0  //* @input @description:"Number of surrogate variables for technical noise removal."

'''
#! /usr/bin/env Rscript

library(RUVSeq)

# common vars
samples_file = "!{samples_file}"
counts_file = "!{counts_file}"
known_batch = "!{known_batch}"
hidden_batch_count = !{hidden_batch_count}

# read raw counts
cts = read.csv(counts_file,row.names=1, header=TRUE, check.names=FALSE)
cts = as.matrix(cts)

# read sample data
coldata = read.table(samples_file, header=TRUE, sep = "\t",
                      strip.white=TRUE)
coldata$group = as.factor(coldata$group)

# parse known batch information
known_batch_list = unlist(strsplit(trimws(known_batch), split=",", fixed=TRUE))

if (length(known_batch_list) > 1){
  known_batch_list = sapply(known_batch_list, FUN = trimws)
}

# intersect batch columns with coldata columns
known_batch_list = intersect(known_batch_list, colnames(coldata))

# create a design matrix based on group and batch if there is any batch
if (length(known_batch_list) == 0){
  design = ~group
} else {
  batch_des = paste0(known_batch_list, collapse="+")
  design = paste0(c(batch_des, "group"), collapse="+")
  design = paste0("~", design)
  design = as.formula(design)
}

design_matrix = model.matrix(design, data=coldata)

# get surrogate variables for hidden batches
if (hidden_batch_count > 0){
    # create expression set object for ruv
    set = newSeqExpressionSet(cts, phenoData=coldata)
    set = betweenLaneNormalization(set, which="upper")
    # fit glm to data using given design
    y = DGEList(counts=counts(set))
    y = calcNormFactors(y, method="upperquartile")
    y = estimateGLMCommonDisp(y, design_matrix)
    y = estimateGLMTagwiseDisp(y, design_matrix)
    fit = glmFit(y, design_matrix)
    lrt = glmLRT(fit, coef=colnames(design_matrix))
    # get model residuals
    edger_res = residuals(fit, type="deviance")
    # get hidden batches using the residuals
    set_res = RUVr(set, rownames(set), k=hidden_batch_count, edger_res)
    # add surrogate variable data to coldata
    coldata = pData(set_res)
    known_batch_list = c(known_batch_list, paste0("W_", seq(hidden_batch_count)))
    final_design = paste0(known_batch_list, collapse="+")
    final_design = paste0("~", final_design, "+group")
    design = as.formula(final_design)
}

save(cts, coldata, design, known_batch_list, file="ruv.RData")

# versions

r.version <- strsplit(version[["version.string"]], " ")[[1]][3]
package.version <- as.character(packageVersion("RUVSeq"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "bioconductor-ruvseq", package.version)
    ),
"versions.yml")

file.copy(".command.sh", "!{task.process}.command.sh")

'''
