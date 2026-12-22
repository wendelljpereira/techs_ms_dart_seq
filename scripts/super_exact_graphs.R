source(snakemake@input[["io"]])
source(snakemake@input[["helpers"]])
p <- snakemake@params
groups <- load_sets(snakemake)
clones <- p[["clones"]]
orders <- list(MG = p[["mg_order"]], PR = p[["pr_order"]])
if (!all(vapply(orders, function(x) identical(sort(x), sort(clones)), logical(1)))) {
    stop("Plot order must contain each study clone once.")
}
families <- list()
for (cl in clones) {
    panel <- list()
    for (t in p[["tissues"]]) for (place in p[["places"]]) {
        panel[[paste(t, place)]] <- groups[[place]][[paste(cl, t, sep = "_")]]
    }
    families[[paste(cl, "across tissues and locations")]] <- panel
}
for (t in p[["tissues"]]) for (place in p[["places"]]) {
    order <- orders[[place]]
    panel <- groups[[place]][paste(order, t, sep = "_")]
    families[[paste(t, place, "across clones")]] <- setNames(panel, order)
}
for (t in p[["tissues"]]) for (mode in p[["modes"]]) {
    order <- switch(mode, unique_MG = orders$MG, unique_PR = orders$PR,
                    intersect_MG_PR = clones, stop("Unknown location class."))
    panel <- lapply(order, function(cl) {
        key <- paste(cl, t, sep = "_")
        location_sets(groups$MG[[key]], groups$PR[[key]])[[mode]]
    })
    families[[paste(t, mode, "across clones")]] <- setNames(panel, order)
}
for (i in seq_along(families)) {
    table <- overlap_summary(families[[i]])
    fwrite(table, snakemake@output[["tables"]][i], sep = "\t", na = "NA")
    plot_overlaps(table, snakemake@output[["plots"]][i], names(families)[i])
}
