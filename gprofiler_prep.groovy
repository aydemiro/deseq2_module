label "pandas"

when:
(task.ext.when == null) || task.ext.when

script:

id_column = "" //* @input @description:"Name of the column containing gene IDs. Use 'index' if your table's first column is its index and it contains the gene IDs." @title:"Input file settings"
stats_column = "" //* @input @description:"Name of the p-value column if the input gene set is to be filtered for a minimum p-value."
stats_cutoff = 0.05 //* @input @description:"Minimum p-value to filter the input gene set, only if stats_column is given."
effect_size_column = "" //* @input @description:"Column name of the gene's weight for filtering and ordering in gene set enrichment analysis." @tooltip:"Typically log2 fold change or similar for differential expression." @title:"Effect size/weight settings"
effect_size_cutoff = 0 //* @input @description:"Cut off value if filtering genes by their weight." @tooltip:"If filtering for a minimum log2 fold change for gene expresison, a value of 0 would include all genes, a value of 1 would include genes with LFC <= -1 and genes with LFC >= 1."
//* @style @multicolumn:{id_column,stats_column,stats_column,stats_cutoff,effect_size_column,effect_size_cutoff}

id_column = task.ext.id_column ?: id_column
stats_column = task.ext.stats_column ?: stats_column
stats_cutoff = task.ext.stats_cutoff ?: stats_cutoff
effect_size_column = task.ext.effect_size_column ?: effect_size_column
effect_size_cutoff = task.ext.effect_size_cutoff ?: effect_size_cutoff

"""
#!/usr/bin/env python3

# convert nextflow variables to python variables

input_file = "${input_file}"
id_column = "${id_column}"

stats_column = "${stats_column}"
stats_cutoff = ${stats_cutoff}
effect_size_column = "${effect_size_column}"
effect_size_cutoff = ${effect_size_cutoff}

# import required modules
import pandas as pd
import copy
from platform import python_version
import subprocess

# load input table
if (id_column == "index"):
    input_table = pd.read_csv(input_file, index_col=0)
    input_table["query_id"] = input_table.index
else:
    input_table = pd.read_csv(input_file)
    input_table["query_id"] = input_table[id_column]

# remove version string if any
input_table["query_id"]= input_table["query_id"].apply(
    lambda a: a.split(".")[0])

# significant gene filter
sig = input_table[stats_column] < stats_cutoff

# upregulated/downregulated gene filters
up = input_table[effect_size_column] > effect_size_cutoff
down = input_table[effect_size_column] < -effect_size_cutoff

# get ids of regulated genes
input_table["up"] = input_table.loc[sig & up, "query_id"]
input_table["down"] = input_table.loc[sig & down, "query_id"]
input_table["sig"] = input_table.loc[sig, "query_id"]

# save upregulated genes sorted by effect size
input_table[["up", "query_id", effect_size_column, stats_column]].rename(
    columns={"up": "query",
             "query_id": "background",
             effect_size_column: "effect_size",
             stats_column: "p_value"}).sort_values("effect_size",
                                                   ascending=False).to_csv(
    "${name}_UP.csv", index=False)

# save downregulated genes sorted by effect size
input_table[["down", "query_id", effect_size_column, stats_column]].rename(
    columns={"down": "query",
             "query_id": "background",
             effect_size_column: "effect_size",
             stats_column: "p_value"}).sort_values("effect_size",
                                                   ascending=True).to_csv(
    "${name}_DOWN.csv", index=False)

# save all significantly regulated genes sorted by p-value
input_table[["sig", "query_id", effect_size_column, stats_column]].rename(
    columns={"sig": "query",
             "query_id": "background",
             effect_size_column: "effect_size",
             stats_column: "p_value"}).sort_values("p_value", 
                                                   ascending=True).to_csv(
    "${name}_SIG.csv", index=False)

# save a complete gene list sorted for effect size
input_table[["query_id", effect_size_column, stats_column]].rename(
    columns={"query_id": "gene",
             effect_size_column: "effect_size",
             stats_column: "p_value"}).sort_values("effect_size", 
                                                   ascending=False).to_csv(
    "${name}_SORTED.csv", index=False)

# versions
versions = {"python": python_version(), "pandas": pd.__version__}
with open("versions.yml", "w") as outfile:
    outfile.write("${task.process}" + ":\\n")
    for v in versions:
        outfile.write("\\t" + v + ": " + versions[v] + "\\n")

subprocess.call(["cp", ".command.sh", "${name}.${task.process}.command.sh"])

"""
