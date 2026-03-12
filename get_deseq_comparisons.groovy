label "r_base"

when:
    (params.run_deseq2 && (params.run_deseq2 == "yes")) || !params.run_deseq2

shell:
'''
#! /usr/bin/env Rscript

samples_file = "!{samples_file}"
compare_file = "!{compare_file}"

# import sample table and convert headers to lowercase
samples <- read.table(samples_file, header=TRUE, sep = "\t",
                      strip.white=TRUE)
# import comparison table and convert headers to lowercase
comparison <- read.table(compare_file, header=TRUE, sep="\t",
                         strip.white=TRUE)
cols <- colnames(comparison)
colnames(comparison) <- tolower(cols)
# parse the compare table to get which comparisons are requested
# comparisons are of two types:
# 1) simple comparisons of group to group
# 2) contrasting two comparisons from the first type
# loop through the table and see which ones are type 1 comparisons
# Both "treats" and "controls" of these comparisons must be
# listed under "groups" of the sampe table.
compare_found <- FALSE
count = 0
for (row in rownames(comparison)){
  if ((comparison[row, "treats"] %in% samples$group)
      && (comparison[row, "controls"] %in% samples$group)){
    compare_found <- TRUE
    if (count == 0) {
      comp_df <- data.frame(comparison[row,])
      count <- 1
    } else {
      comp_df <- rbind(comp_df, comparison[row,])
    }
  }
}
# find type 2 contrasts. Both treats and controls of these
# comparisons must be listed under the "names" of the type 1
# comparisons.
count = 0
contrast_found <- FALSE
for (row in rownames(comparison)){
  if ((comparison[row, "treats"] %in% comp_df$names)
      && (comparison[row, "controls"] %in% comp_df$names)){
    contrast_found <- TRUE
    nom <- as.character(comparison[row, "treats"])
    denom <- as.character(comparison[row, "controls"])
    nom_contributors <- comparison[comparison$names == nom,
                                   c("treats", "controls")]
    names(nom_contributors) <- c("nom_treats", "nom_controls")
    denom_contributors <- comparison[comparison$names == denom,
                                     c("treats", "controls")]
    names(denom_contributors) <- c("denom_treats", "denom_controls")
    contributors <- cbind(nom_contributors, denom_contributors)
    if (count == 0){
      cont_df <- data.frame(comparison[row, ])
      cont_df <- cbind(cont_df, contributors)
      count <- 1
    } else {
      cont_df <- rbind(cont_df, cbind(comparison[row,], contributors))
    }
  }
}
if (compare_found){
    saveRDS(comp_df, "comparisons.RDS")
}
if (contrast_found){
    saveRDS(cont_df, "contrasts.RDS")
}

# versions

r.version <- strsplit(version[["version.string"]], " ")[[1]][3]

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version)
    ),
"versions.yml")

file.copy(".command.sh", "!{task.process}.command.sh")
'''
