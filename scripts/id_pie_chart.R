source(snakemake@input[["io"]])
source(snakemake@input[["context"]])
suppressPackageStartupMessages(library(ggplot2))

input <- snakemake@input
p <- snakemake@params
groups <- list()
for (i in seq_along(p[["groups"]])) {
    calls <- read_groups(input[["calls"]][i])
    for (cl in p[["clones"]]) for (t in p[["tissues"]]) {
        name <- paste(cl, t, sep = "_")
        if (!name %in% names(calls)) stop("Missing group in the methylated-site table.")
        groups[[paste("group", p[["groups"]][i], name, sep = "_")]] <- calls[[name]]
    }
}
ids <- lapply(c("p4_out4", "p4_out1", "p2_out1", "p4_out3", "p2_out2", "p3_out2", "p4_out2"),
              function(name) context_ids(input[[name]]))
called <- unique(unlist(groups, use.names = FALSE))
classified <- unlist(ids, use.names = FALSE)
if (anyDuplicated(classified) || !setequal(called, classified)) {
    stop("Each consensus site must have exactly one genomic context.")
}

labels <- c("Gene", "TEs", "Intergenic", "Unknown", "Intron or UTR", "Exon",
            "TE - intergenic", "TE inside an intron or UTR", "Intergenic and outside of the TEs",
            "Overlaps of genes", "Overlaps of exons with TEs")
colours <- setNames(c("#7540A1", "#167458", "#326FA3", "#71757C", "#BE99DE", "#9661C0",
                      "#209E79", "#7AC7A6", "#74B6DC", "#989DA8", "#B6BCC2"), labels)

plot_context <- function(sites, title, table_path, plot_path) {
    counts <- vapply(ids, function(x) sum(x %in% sites), integer(1))
    totals <- c(sum(counts[1:2]), sum(counts[3:4]), counts[5], sum(counts[6:7]))
    tab <- data.frame(count = c(totals, counts), ring = rep(c("x", "y"), c(4, 7)), category = labels)
    tab$fraction <- tab$count / max(1L, length(sites))
    tab$ymax <- ave(tab$fraction, tab$ring, FUN = cumsum)
    tab$ymin <- tab$ymax - tab$fraction
    tab$xmax <- ifelse(tab$ring == "x", 4, 5)
    tab$xmin <- tab$xmax - 1
    write.table(tab, table_path, sep = "\t", quote = FALSE, row.names = FALSE)
    svg(plot_path, width = 10, height = 7)
    on.exit(dev.off())
    if (!length(sites)) {
        plot.new()
        text(0.5, 0.5, paste(title, "has no methylated sites"))
        return(invisible(NULL))
    }
    p <- ggplot(tab, aes(ymax = ymax, ymin = ymin, xmax = xmax, xmin = xmin, fill = category)) +
        geom_rect(colour = "white", linewidth = 0.3) +
        geom_text(data = tab[tab$fraction >= 0.04, ],
                  aes(x = xmax - 0.5, y = (ymax + ymin) / 2, label = count),
                  inherit.aes = FALSE, size = 3.6) +
        annotate("text", x = 0, y = 0, label = paste(length(sites), "sites")) +
        coord_polar(theta = "y") + xlim(0, 5.5) + theme_void(base_size = 12) +
        scale_fill_manual(values = colours, breaks = labels) +
        labs(title = title, fill = "Genomic context") +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    print(p)
}

sets <- c(list("All clones, tissues and locations" = called), groups)
for (i in seq_along(sets)) {
    plot_context(sets[[i]], gsub("_", " ", names(sets)[i], fixed = TRUE),
                 snakemake@output[["tables"]][i], snakemake@output[["charts"]][i])
}
