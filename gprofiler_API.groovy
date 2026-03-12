label "requests"
label "memory_medium"

errorStrategy { task.attempt < 3 ? 'retry' : 'ignore' }

maxRetries  2

when:
(task.ext.when == null) || task.ext.when

script:

params.gprofiler_name = "" //* @input

run_gprofiler2 = true //* @checkbox @description:"Run gene enrichment analysis using gprofiler2."

ordered_query = "no" //* @dropdown @options:"yes,no" @description:"Query is ordered such that the genes on top rows have more weight."
stats_domain = "annotated" //* @dropdown @options:"annotated,known" @description:"Use all genes in the background gene set (known) or only those that have annotations (annotated)."
significant_only = "no" //* @dropdown @options:"yes,no" @description:"Report only significan results."
highlight = "yes" //* @dropdown @options:"yes,no" @description:"Highlight terms driving multiple annotations as a way of reducing redundancy."
pAdjustMethod = "g_SCS" //* @dropdown @options:"g_SCS","bonferroni","fdr","analytical" @description:"Multiple testing correction method to use."
qvalueCutoff = 0.05 //* @input @description:"Minimum adjusted p-value for output terms."
exclude_iea = "no" //* @dropdown @options:"yes,no" @description:"Exclude electronically annotated terms."

//* @style @condition:{run_gprofiler2=true,ordered_query,stats_domain,significant_only,highlight,pAdjustMethod,qvalueCutoff,exclude_iea},{run_gprofiler2=false} @multicolumn:{ordered_query,stats_domain,significant_only,highlight,pAdjustMethod,qvalueCutoff,exclude_iea}

run_gprofiler2 = task.ext.run_gprofiler2 ?: run_gprofiler2
ordered_query = task.ext.ordered_query ?: ordered_query
stats_domain = task.ext.stats_domain ?: stats_domain
significant_only = task.ext.significant_only ?: significant_only
highlight = task.ext.highlight ?: highlight
pAdjustMethod = task.ext.pAdjustMethod ?: pAdjustMethod
qvalueCutoff = task.ext.stats_qvalueCutoffcolumn ?: qvalueCutoff
exclude_iea = task.ext.exclude_iea ?: exclude_iea

"""
#!/usr/bin/env python3

# convert nextflow variables to python variables
input_file = "${input_file}"
stats_domain = "${stats_domain}"
significant_only = "${significant_only}"
pAdjustMethod = "${pAdjustMethod}"
qvalueCutoff = ${qvalueCutoff}
exclude_iea = "${exclude_iea}"
ordered_query = "${ordered_query}"
highlight = "${highlight}"

if significant_only == "no":
    highlight = "no"

organism = "${params.gprofiler_name}"
query_name = "${name}"

# import required modules
import pandas as pd
import numpy as np
import requests
import copy
from platform import python_version
import subprocess

# load input file
query_df = pd.read_csv(input_file)

# get query gene list
query = list(query_df["query"].dropna().values)

# prepare query dictionary
query_dict = {'organism': organism,
              'query': {query_name: query},
              'sources' :[],
              'domain_scope': stats_domain,
              "highlight": highlight == "yes",
              "all_results": significant_only != "yes",
              "user_threshold": qvalueCutoff,
              "ordered": ordered_query == "yes",
              "significance_threshold_method": pAdjustMethod,
              "no_iea": exclude_iea == "yes"}

# check if background genes exist in the input
if "background" in query_df.columns:
    background = list(query_df["background"].dropna().values)
    if len(background) > 0:
        # change background information and domain if bg is given
        query_dict["background"] = background
        query_dict["domain_scope"] = "custom_" + query_dict["domain_scope"]

# get gene enrichment from gprofiler server

r = requests.post(
    url='https://biit.cs.ut.ee/gprofiler/api/gost/profile/',
    json=query_dict,
    headers={
    'User-Agent':'FullPythonRequest'
    }
)

# check response from server for failure.
# Print and raise exception if result is not ok
if not r.ok:
    msg= (("API request failed with status code: {}. "
           "Message from the gprofiler server was: {}")).format(
              r.status_code, r.text)
    raise Exception(msg)

# get results if request is successful
res = r.json()

# convert to pandas dataframe
results = pd.DataFrame.from_records([
    {k:v for k,v in res_dict.items() }
    for res_dict in res["result"]])

# list of genes intersecting the terms are not given directly
# we will extract this information from metadata of the results
meta = res["meta"]

# get mapping of gene names to ensembl ids
mapping = meta["genes_metadata"]["query"][query_name]["mapping"]

# get the list of ensembl ids of the query
ensids = meta["genes_metadata"]["query"][query_name]["ensgs"]

# create a list of gene names for the query
# we don't simply use the query list we provide because not all of them are used
# and if not used, they are not included in the mappings, lists etc.
gene_names = []
for ens in ensids:
    names_found = []
    for k,v in mapping.items():
        if ens in v:
            names_found.append(k)
    gene_names.append(",".join(names_found))

# convert to array for easy indexing
gene_names = np.array(gene_names)

# create a function for converting the intersection list from the results
# object to comma separated gene names
def get_intersection(intersect_list):
    intersect_index = [len(i) > 0 for i in intersect_list]
    intersect_names = gene_names[intersect_index]
    return ",".join(sorted(intersect_names))

# get the comma separated intersection genes
results["intersection"] = results["intersections"].apply(get_intersection)

# remove unnecessary columns
results.drop(columns={"intersections", "goshv"}, inplace=True)

# get fold enrichment values for all annotations
results["Fold Enrichment"] = ((results["intersection_size"] / results["query_size"])
                         /(results["term_size"] / results["effective_domain_size"]))

# save results
results.to_csv(query_name + ".gprofiler.csv", index=False)

# create a GEM  file for use in cytoscape if desired
results["FDR"] = results["p_value"]
results["Phenotype"] = "+1"
gem = results[["native", "name", "p_value", "FDR", "Phenotype", "intersection"]]
gem.columns = ["GO.ID", "Description", "p.Val", "FDR", "Phenotype", "Genes"]
gem.to_csv(query_name + ".gprofiler.gem.csv", sep = "\t", index=False)

# versions
versions = {"python": python_version(), "pandas": pd.__version__,
            "numpy": np.__version__, "requests": requests.__version__}
with open("versions.yml", "w") as outfile:
    outfile.write("${task.process}" + ":\\n")
    for v in versions:
        outfile.write("\\t" + v + ": " + versions[v] + "\\n")

subprocess.call(["cp", ".command.sh", "${name}.${task.process}.command.sh"])

"""
