label "deseq2"

when: ((params.run_deseq2 && (params.run_deseq2 == "yes")) || !params.run_deseq2) && (contrast_file.name != "")

shell:

'''
#! /usr/bin/env Rscript

library("DESeq2")
cont_df <- readRDS("!{contrast_file}")
dds <- readRDS("!{dds_file}")

cooksCut = as.logical("!{cooksCut}")
lfcCut = !{lfc_test}
if (lfcCut < 0) lfcCut = 0
alt_hypothesis = "!{alt_hypothesis}"
shrink_lfc = "!{shrink_lfc}" == "yes"
max_sample_drop = !{max_sample_drop_DE}
min_gene_count = !{min_gene_count_DE}

reference_level <- levels(dds$group)[1]

for (row in rownames(cont_df)){
  nom_treats <- as.character(cont_df[row, "nom_treats"])
  nom_controls <- as.character(cont_df[row, "nom_controls"])
  denom_treats <- as.character(cont_df[row, "denom_treats"])
  denom_controls <- as.character(cont_df[row, "denom_controls"])
  cold <- colData(dds)

  nom <- c()
  denom <- c()
  if (nom_treats != reference_level){
    nom <- c(nom, paste0("group_", nom_treats, "_vs_", reference_level))
  }
  if (denom_controls != reference_level){
    nom <- c(nom, paste0("group_", denom_controls, "_vs_", reference_level))
  }
  if (nom_controls != reference_level){
    denom <- c(denom, paste0("group_", nom_controls, "_vs_", reference_level))
  }
  if (denom_treats != reference_level){
    denom <- c(denom, paste0("group_", denom_treats, "_vs_", reference_level))
  }

  # filter genes that lack sufficient expression in both groups
  nom_treats_samples <- cold[cold$group %in% nom_treats, "sample_name"]
  nom_controls_samples <- cold[cold$group %in% nom_controls, "sample_name"]
  denom_treats_samples <- cold[cold$group %in% denom_treats, "sample_name"]
  denom_controls_samples <- cold[cold$group %in% denom_controls, "sample_name"]

  counts <- assay(dds)
  keep <- rowSums(counts[, nom_treats_samples] < min_gene_count) <= max_sample_drop |
    rowSums(counts[, nom_controls_samples] < min_gene_count) <= max_sample_drop |
    rowSums(counts[, denom_treats_samples] < min_gene_count) <= max_sample_drop |
    rowSums(counts[, denom_controls_samples] < min_gene_count) <= max_sample_drop

  res <- results(dds[keep,], contrast=list(nom, denom), lfcThreshold = lfcCut,
                 altHypothesis=alt_hypothesis, cooksCutoff = cooksCut)

  if (shrink_lfc){
      res = lfcShrink(dds, type="ashr", res=res, lfcThreshold=lfcCut)
  }
  res$padj <- ifelse(is.na(res$padj), 1, res$padj)

  # save results
  comp_name <- as.character(cont_df[row, "names"])
  comp_samples <- c(nom_treats_samples, nom_controls_samples,
                    denom_treats_samples, denom_controls_samples)

  save(res, comp_name, comp_samples, cold, file = paste0(comp_name, ".RData"))
}

# versions

r.version <- strsplit(version[["version.string"]], " ")[[1]][3]
package.version <- as.character(packageVersion("DESeq2"))

writeLines(
    c(
        "!{task.process}:",
        paste("\t", "r-base:", r.version),
        paste("\t", "DESeq2", package.version)
    ),
"versions.yml")

file.copy(".command.sh", "!{task.process}.command.sh")
'''
