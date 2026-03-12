library("edgeR")

raw_cts = read.csv("data/hg/gene_counts.csv", row.names = 1)
head(raw_cts)

norm_factor = calcNormFactors(object = raw_cts, method = "TMM")

## raw library size:
lib_size = colSums(raw_cts)

## size factors (for dividing the cts by)
size_factors =  norm_factor * lib_size / 1000000

## size factors (for multiplying the cts by)
size_factors_mult <- 1/size_factors
data.frame(size_factors_mult)

write.csv(data.frame(size_factors_mult), "data/hg/test_size_factors_mult.csv", quote=FALSE)
