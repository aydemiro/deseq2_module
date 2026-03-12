
min_gene_count_DE = 10 //* @input @description:"Filter genes with less then this count." @tooltip:"Used with minSamples parameter."  @title:"Options for filtering low count genes."
max_sample_drop_DE = 0 //* @input @description:"Filter genes if no group/condition has at most this many samples below min_gene_count threshold. For example, if min_gene_count is 5 and max_sample_drop is 0, you require that all samples from at least one group to have 5 counts for a gene to keep it in the analysis. The filter is applied for each comparison/contrast. i.e. a gene will not be used in a specific comparison if it does not meet the minimum count/sample criteria even if it is used in the overall analysis." @tooltip:"Used with min_gene_count parameter"

cooksCut = "true" //* @dropdown @options:"true","false" @description:"If true, use cooksCutOff to remove genes with extreme outlier samples." @title: "DESeq2 settings"
lfc_test = 0 //* @input @description:"Null hyphothesis fold change. See also the 'alt_hypothesis' parameter."
alt_hypothesis = "greaterAbs" //* @dropdown @description:"Alternative hypothesis to test. This is 'greaterAbs' along with 'lfc_test=0' for most users, testing whether the absolute log fold change in gene expression is greater than 0. Set to 'greater', for example, to test for gene upregulation only. " @options:"greaterAbs,lessAbs,greater,less"
shrink_lfc = "no" //* @dropdown @description:"Moderate log fold change values." @options:"yes,no"

fdr_cutoff = 0.05 //* @input @description:"FDR (padj) cutoff to select differentially expressed genes for DE heatmaps." @title:"Filters for DE heatmaps"
fc_plot_cutoff = 1 //* @input @description:"FoldChange cutoff to select differentially expressed genes for DE heatmaps. Default value 1 means no cut off."

//* @style @multicolumn:{min_gene_count,max_sample_drop},{cooksCut_DE,fcCut_DE,shrink_lfc_DE},{variance_stabilization_method,fitType},{fdr_cutoff,fc_plot_cutoff}

params.run_deseq2 = "yes" //* @dropdown @options:"yes","no" @show_settings:"DESeq2_module_deseq_prepare,DESeq2_module_plot_pca,DESeq2_module_volcano_plot,DESeq2_module_ruvseq_ruvr,DESeq2_module_cprofiler,DESeq2_module_gprofiler" @description:"Perform differential gene expression analysis using DESeq2."
