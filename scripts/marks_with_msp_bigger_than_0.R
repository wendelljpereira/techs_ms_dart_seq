source(snakemake@input[["io"]])
source(snakemake@input[["design"]])
p <- snakemake@params
counts <- read_counts(snakemake@input[["counts"]], ",")
info <- library_info(names(counts)[-1], p[["groups"]], p[["clones"]], p[["tissues"]])
positive <- positive_sets(counts)
for (i in seq_along(p[["groups"]])) {
    write_groups(positive[info$group == p[["groups"]][i]], snakemake@output[[i]])
}
