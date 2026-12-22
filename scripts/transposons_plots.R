source(snakemake@input[["io"]])
source(snakemake@input[["context"]])
source(snakemake@input[["helpers"]])
p <- snakemake@params
sets <- load_sets(snakemake)
te <- context_rows(snakemake@input[["te"]], 4L)
overlaps <- context_rows(snakemake@input[["hits"]], 11L)

# Labels can occur at more than one locus. Retain coordinates in the IDs.
locus <- function(chr, start, end, name) paste(chr, start, end, name, sep = ":")
genome <- unique(locus(te$V1, te$V2, te$V3, te$V4))
lookup <- split(locus(overlaps$V7, overlaps$V8, overlaps$V9, overlaps$V10), overlaps$V4)
to_loci <- function(ids) {
    unique(as.character(unlist(lookup[intersect(ids, names(lookup))], use.names = FALSE)))
}

catalogue <- list(Genome = genome)
panel <- 0L
for (i in seq_along(p[["places"]])) {
    place <- p[["places"]][i]
    calls <- lapply(sets[[place]], function(x) to_loci(x$calls))
    write_groups(calls, snakemake@output[["calls"]][i])
    names(calls) <- paste(place, names(calls), sep = "_")
    catalogue <- c(catalogue, calls)
    for (t in p[["tissues"]]) {
        panel <- panel + 1L
        keys <- paste(p[["clones"]], t, sep = "_")
        inputs <- setNames(sets[[place]][keys], p[["clones"]])
        result <- overlap_summary(inputs, to_loci)
        fwrite(result, snakemake@output[["tables"]][panel], sep = "\t", na = "NA")
        plot_overlaps(result, snakemake@output[["plots"]][panel],
                      paste("Non-exonic transposable elements", place, t), "TE loci")
    }
}

# Use the study's TE codes. A comma-separated nested annotation is counted
# once. Unknown labels stay visible and contribute to the total.
codes <- c(MAVERICK = "DMX", CACTA = "DTX", HELITRON = "DHX", MITE = "DXX-MITE",
           DNA_general = "DXX_Blc", "DIRS/VIPER" = "RYX", LINE = "RIX", LTR = "RLX",
           LARD = "RXX-LARD", TRIM = "RXX-TRIM", SINE = "RSX", RNA_general = "RXX_Blc")
classes <- c(names(codes), "Nested TEs", "Unclassified")
labels <- te$V4[match(genome, locus(te$V1, te$V2, te$V3, te$V4))]
kind <- rep("Unclassified", length(genome))
for (code in names(codes)) {
    kind[grepl(codes[[code]], labels, fixed = TRUE)] <- code
}
kind[grepl(",", labels, fixed = TRUE)] <- "Nested TEs"
names(kind) <- genome

values <- vapply(catalogue, function(ids) {
    tabulate(match(kind[ids], classes), nbins = length(classes))
}, integer(length(classes)))
rownames(values) <- classes
relative <- sweep(values, 2L, pmax(1, colSums(values)), "/")
tab <- data.frame(sample = rep(names(catalogue), each = length(classes)),
                  class = rep(classes, length(catalogue)), count = as.vector(values),
                  fraction = as.vector(relative))
fwrite(tab, snakemake@output[["classes"]], sep = "\t")
colors <- hcl.colors(length(classes), "Dynamic")
for (i in 1:2) {
    data <- if (i == 1L) values else relative
    svg(snakemake@output[["bars"]][i], width = 14, height = 8)
    par(mar = c(9, 5, 3, 13))
    barplot(data, col = colors, border = NA, las = 2, cex.names = 0.85,
            ylim = c(0, max(1, colSums(data))), ylab = if (i == 1L) "TE loci" else "Fraction of TE loci",
            main = "All annotated loci and loci with non-exonic methylation calls")
    legend("topright", legend = classes, inset = c(-0.20, 0), xpd = TRUE, fill = colors, bty = "n")
    dev.off()
}
