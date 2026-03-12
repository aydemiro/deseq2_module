label "limma"

shell:

try { dds_file } catch (MissingPropertyException ex) { dds_file = "" }
try { samples_file } catch (MissingPropertyException ex) { samples_file = "" }
try { counts_file } catch (MissingPropertyException ex) { counts_file = "" }
try { known_batch } catch (MissingPropertyException ex) { known_batch = "" }

'''
#! /usr/bin/env Rscript

dds_file = "!{dds_file}"
samples_file = "!{samples_file}"
counts_file = "!{counts_file}"
known_batch = "!{known_batch}"

# load data from Create DDS process (if provided) containing:
# log transformed normalized read count matrix: mat
# sample data with batches added: coldata
# list of all batch columns known_batch_list
if (dds_file != "") {
  load(dds_file)
} else {
  # read raw counts
  mat = read.csv(counts_file,row.names=1, header=TRUE, check.names=FALSE)
  mat = as.matrix(mat)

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
}

# batch removal and saving data for plotting
# plot the log scale data without batch removal
if (length(known_batch_list) == 0) {
  title_suffix = ""
} else {
  title_suffix = " without batch correction"
}
batch_number = 0
file_prefix = paste0("batch_", batch_number)
file_name = paste0(file_prefix, ".RData")
count_matrix = mat
save(count_matrix, coldata, file_prefix, title_suffix, file=file_name)

if(length(known_batch_list) > 0){
  # create count matrix after each batch removal
  for (batch_number in seq(length(known_batch_list))){
    b = paste0(known_batch_list[1:batch_number], collapse="+")
    batch_design = model.matrix(as.formula(paste0("~", b)), data=coldata)
    count_matrix = limma::removeBatchEffect(
      mat, covariates=batch_design, design=model.matrix(~ group, data=coldata))
    file_prefix = paste0("batch_", batch_number)
    file_name = paste0(file_prefix, ".RData")
    title_suffix = paste0(" after batch affect removal for columns:\n",
                          paste0(known_batch_list[1:batch_number], collapse=", "))
    save(count_matrix, coldata, file_prefix, title_suffix, file=file_name)
    write.csv(count_matrix, paste0(file_prefix, "_", b, "_removed_counts.csv"))
  }
}

# save the final data again for de plotting
save(count_matrix, coldata, file_prefix, title_suffix, file="final.RData")
write.csv(count_matrix, "batch_removed_counts.csv")

# versions

r.version <- strsplit(version[["version.string"]], " ")[[1]][3]
package.version <- as.character(packageVersion("limma"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "bioconductor-limma", package.version)
    ),
"versions.yml")

file.copy(".command.sh", "!{task.process}.command.sh")
'''
