source(snakemake@input[["io"]])
source(snakemake@input[["design"]])
p <- snakemake@params
counts <- read_counts(snakemake@input[["counts"]], ",")
info <- library_info(names(counts)[-1], p[["groups"]], p[["clones"]], p[["tissues"]])
sites <- read_bed(snakemake@input[["sites"]])
tags <- unique(unlist(strsplit(sites$id, "|", fixed = TRUE), use.names = FALSE))
if (!all(tags %in% counts$Geneid)) stop("A methylated site refers to an unknown tag.")
x <- t(as.matrix(counts[counts$Geneid %in% tags, -1, drop = FALSE]))
place <- c("2" = "MG", "3" = "PR")

plot_pca <- function(label, selected, frame = FALSE, mspi = FALSE, by_clone = FALSE) {
    if (mspi) selected <- selected & info$enzyme == "ms"
    prefix <- if (mspi && !by_clone) "PAC_by_" else "PCA_by_"
    name <- paste0(prefix, label, if (mspi) "_only_mspI" else "",
                   if (frame) "_with_frame.svg" else "_no_frame.svg")
    out <- unlist(snakemake@output, use.names = FALSE)
    path <- out[basename(out) == name]
    if (length(path) != 1L) stop("Unexpected PCA output name ", name)
    svg(path, width = 10, height = 7)
    on.exit(dev.off())
    mat <- x[selected, , drop = FALSE]
    if (ncol(mat)) mat <- mat[, apply(mat, 2L, sd) > 0, drop = FALSE]
    heading <- paste(gsub("_", " / ", label), if (mspi) "MspI only" else "MspI and HpaII")
    if (ncol(mat) < 2L) {
        plot.new()
        title(main = heading)
        text(0.5, 0.5, "Fewer than two variable methylated tags")
        return(invisible(NULL))
    }

    # Preserve the study's unscaled, centered per-clone MspI-only view.
    fit <- prcomp(mat, center = TRUE, scale. = !(by_clone && mspi), rank. = 2L)
    xy <- fit$x[, 1:2, drop = FALSE]
    explained <- 100 * fit$sdev[1:2]^2 / sum(fit$sdev^2)
    annotation <- info[selected, ]
    classes <- paste(annotation$clone, place[annotation$group])
    labels <- sort(unique(classes))
    colors <- setNames(hcl.colors(length(labels), "Dark 3"), labels)
    shapes <- c(ms = 16, hp = 17)
    par(mar = c(5, 5, 4, 10))
    plot(xy, type = "n", xlab = sprintf("PC1 (%.1f%%)", explained[1]),
         ylab = sprintf("PC2 (%.1f%%)", explained[2]), main = heading)
    if (frame) for (key in labels) {
        cloud <- xy[classes == key, , drop = FALSE]
        if (nrow(cloud) < 3L) next
        # Descriptive normal ellipses require a nonsingular covariance.
        eig <- eigen(cov(cloud), symmetric = TRUE)
        if (min(eig$values) <= 0) next
        angle <- seq(0, 2 * pi, length.out = 121)
        ellipse <- cbind(cos(angle), sin(angle)) %*% diag(sqrt(eig$values * qchisq(0.95, 2))) %*%
            t(eig$vectors)
        lines(sweep(ellipse, 2, colMeans(cloud), "+"), col = colors[key])
    }
    points(xy, col = colors[classes], pch = shapes[annotation$enzyme], cex = 1.3)
    legend("topright", inset = c(-0.25, 0), legend = labels, pch = 16, col = colors,
           xpd = TRUE, bty = "n", cex = 0.9)
    if (!mspi) legend("bottomright", inset = c(-0.25, 0), legend = c("MspI", "HpaII"),
                      pch = shapes, xpd = TRUE, bty = "n")
}

for (t in p[["tissues"]]) for (cl in c("", p[["clones"]])) {
    selected <- info$tissue == t & (!nzchar(cl) | info$clone == cl)
    label <- if (nzchar(cl)) paste(cl, t, sep = "_") else t
    plot_pca(label, selected, frame = TRUE, by_clone = nzchar(cl))
    plot_pca(label, selected, by_clone = nzchar(cl))
    plot_pca(label, selected, mspi = TRUE, by_clone = nzchar(cl))
}
