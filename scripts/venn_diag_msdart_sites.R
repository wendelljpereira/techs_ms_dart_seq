source(snakemake@input[["io"]])
source(snakemake@input[["helpers"]])
p <- snakemake@params
groups <- load_sets(snakemake)
audit <- list()
files <- snakemake@output[["ids"]]
plots <- snakemake@output[["plots"]]
for (cl in p[["clones"]]) {
    plot <- plots[basename(plots) == paste0(cl, "_venn_plots_marks.svg")]
    svg(plot, width = 11, height = 4.7)
    par(mfrow = c(1, 2), mar = c(1, 1, 2, 1))
    for (i in seq_along(p[["tissues"]])) {
        t <- p[["tissues"]][i]
        key <- paste(cl, t, sep = "_")
        mg <- groups$MG[[key]]
        pr <- groups$PR[[key]]
        sets <- location_sets(mg, pr)
        common <- sets[[1]]$eligible
        values <- vapply(sets, function(x) length(x$calls), integer(1))
        for (j in seq_along(sets)) {
            label <- paste0(cl, p[["suffixes"]][(i - 1L) * 3L + j])
            writeLines(sets[[j]]$calls, files[basename(files) == label])
        }
        audit[[key]] <- data.frame(clone = cl, tissue = t, shared_eligible = length(common),
            MG_only = values[[1]], both = values[[2]], PR_only = values[[3]],
            neither = length(common) - sum(values),
            MG_calls_outside_shared = length(setdiff(mg$calls, common)),
            PR_calls_outside_shared = length(setdiff(pr$calls, common)))

        plot.new()
        plot.window(xlim = c(-2, 2), ylim = c(-1.65, 1.6), asp = 1)
        title(main = paste(cl, t, sep = "  /  "))
        symbols(c(-0.58, 0.58), c(0, 0), circles = c(1.12, 1.12), inches = FALSE,
                fg = c("#16656C", "#9A4817"), bg = c("#299D9C55", "#F3A45466"), add = TRUE)
        text(c(-1, 1), 1.31, c("MG", "PR"), font = 2)
        text(c(-1.06, 0, 1.06), 0, values)
        text(0, -1.4, paste(length(common), "eligible sites in both locations (circles not to scale)"), cex = 0.8)
    }
    dev.off()
}
fwrite(do.call(rbind, audit), snakemake@output[["table"]], sep = "\t")
