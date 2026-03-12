label "deseq2"

when: ((params.run_deseq2 && (params.run_deseq2 == "yes")) || !params.run_deseq2) && (comparison_file.name != "")

shell:

'''
#! /usr/bin/env Rscript

comparison_file = "!{comparison_file}"
dds_file = "!{dds_file}"
lfc_test = !{lfc_test}

shrink_lfc = "!{shrink_lfc}" == "yes"
alt_hypothesis = "!{alt_hypothesis}"
max_sample_drop = !{max_sample_drop_DE}
min_gene_count = !{min_gene_count_DE}
cooksCut = as.logical("!{cooksCut}")

library("DESeq2")
library("ashr")

comp_df = readRDS(comparison_file)
dds = readRDS(dds_file)

lfcCut = lfc_test
if (lfcCut < 0) lfcCut = 0

for (row in rownames(comp_df)){
  nom = as.character(comp_df[row, "treats"])
  denom = as.character(comp_df[row, "controls"])
  cold = colData(dds)

  # filter genes that lack sufficient expression in both groups
  nom_samples = cold[cold$group %in% nom, "sample_name"]
  denom_samples = cold[cold$group %in% denom, "sample_name"]
  counts = assay(dds)
  keep = rowSums(counts[, nom_samples] < min_gene_count) <= max_sample_drop |
          rowSums(counts[, denom_samples] < min_gene_count) <= max_sample_drop
  res = results(dds[keep,], contrast=c("group", nom, denom), lfcThreshold = lfcCut,
                 altHypothesis=alt_hypothesis, cooksCutoff = cooksCut)

  if (shrink_lfc){
      res = lfcShrink(dds, type="ashr", res=res, lfcThreshold=lfcCut)
  }

  res$padj = ifelse(is.na(res$padj), 1, res$padj)

  # save output
  comp_samples = c(nom_samples, denom_samples)
  comp_name = comp_df[row, "names"]

  save(res, comp_name, comp_samples, cold, file = paste0(comp_name, ".RData"))
}

# versions

r.version = strsplit(version[["version.string"]], " ")[[1]][3]
package.version = as.character(packageVersion("DESeq2"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "DESeq2", package.version)
    ),
"versions.yml")

file.copy(".command.sh", "!{task.process}.command.sh")
'''
