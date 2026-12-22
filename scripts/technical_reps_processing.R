source(snakemake@input[["io"]])
source(snakemake@input[["design"]])
p <- snakemake@params
results <- average_technical(read_counts(snakemake@input[["counts"]]),
                             as.character(unlist(p[["technical"]])), p[["groups"]],
                             p[["clones"]], p[["tissues"]])
fwrite(results$correlations, snakemake@output[["correlations"]], sep = "\t", na = "NA")
fwrite(results$audit, snakemake@output[["key"]], sep = "\t")
fwrite(results$counts, snakemake@output[["counts"]], sep = "\t")
