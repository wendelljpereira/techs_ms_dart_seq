source(snakemake@input[["io"]])
source(snakemake@input[["helpers"]])
lookup <- site_lookup(read_bed(snakemake@input[["merged"]]))
for (i in seq_along(snakemake@params[["groups"]])) {
    for (kind in c("calls", "eligible")) {
        groups <- read_groups(snakemake@input[[kind]][i])
        write_groups(lapply(groups, as_sites, lookup = lookup), snakemake@output[[kind]][i])
    }
}
