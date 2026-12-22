source(snakemake@input[["io"]])
sites <- read_bed(snakemake@input[["merged"]])
groups <- lapply(snakemake@input[["calls"]], read_groups)
ids <- unique(unlist(groups, use.names = FALSE))
if (!all(ids %in% sites$id)) stop("Unknown site in the methylated-site calls.")
selected <- sites[sites$id %in% ids, , drop = FALSE]
write_bed(selected, snakemake@output[["all_sites"]])
write_bed(selected[selected$strand == "+", , drop = FALSE], snakemake@output[["plus"]])
