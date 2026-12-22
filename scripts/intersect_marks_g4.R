source(snakemake@input[["io"]])
source(snakemake@input[["design"]])
p <- snakemake@params
positive <- do.call(c, lapply(snakemake@input[["positive"]], read_groups))
info <- library_info(names(positive), p[["groups"]], p[["clones"]], p[["tissues"]])
sets <- intersections(positive, info, p[["groups"]], p[["clones"]], p[["tissues"]])
write_groups(sets$samples, snakemake@output[["samples"]])
write_groups(sets$groups, snakemake@output[["groups"]])
for (t in p[["tissues"]]) {
    write_groups(sets$tissue[paste0("all_", t)], snakemake@output[[t]])
}
