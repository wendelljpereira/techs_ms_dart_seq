# Each CpG is represented by the merged ID on the plus strand. Distinct
# supporting tags at the same CpG contribute at most one site to a group.
site_lookup <- function(bed) {
    sites <- bed$id[bed$strand == "+"]
    members <- strsplit(sites, "|", fixed = TRUE)
    labels <- as.character(unlist(members, use.names = FALSE))
    if (anyDuplicated(sites) || anyDuplicated(labels) || any(!nzchar(labels)) ||
        !all(bed$id %in% sites)) stop("Ambiguous or incomplete tag-to-site mapping.")
    setNames(rep(sites, lengths(members)), labels)
}

as_sites <- function(tags, lookup) {
    if (!all(tags %in% names(lookup))) stop("A reported tag is missing from the merged BED.")
    unique(unname(lookup[tags]))
}

site_set <- function(eligible, calls) {
    if (!all(calls %in% eligible)) stop("Every called site must also be eligible.")
    list(eligible = unique(eligible), calls = unique(calls))
}

load_sets <- function(job) {
    p <- job@params
    result <- list()
    expected <- as.vector(outer(p[["clones"]], p[["tissues"]], paste, sep = "_"))
    for (i in seq_along(p[["groups"]])) {
        calls <- read_groups(job@input[["calls"]][i])
        eligible <- read_groups(job@input[["eligible"]][i])
        if (!setequal(names(calls), expected) || !setequal(names(eligible), expected)) {
            stop("Missing or unexpected columns in the site tables.")
        }
        result[[p[["places"]][i]]] <- Map(site_set, eligible[expected], calls[expected])
    }
    result
}

# A call cannot be classified as location-specific if the other location
# could not have made a call. Both locations contribute to this population.
location_sets <- function(mg, pr) {
    common <- intersect(mg$eligible, pr$eligible)
    a <- intersect(mg$calls, common)
    b <- intersect(pr$calls, common)
    list(unique_MG = site_set(common, setdiff(a, b)),
         intersect_MG_PR = site_set(common, intersect(a, b)),
         unique_PR = site_set(common, setdiff(b, a)))
}

# Exact upper tail for the intersection of independent fixed-size subsets.
# The function cpsets(x, ..., lower.tail = FALSE) evaluates P(X > x).
overlap_tail <- function(observed, sizes, n) {
    if (!n || any(sizes == 0L) || length(sizes) < 2L) return(NA_real_)
    if (!observed) return(1)
    variable <- sizes[sizes < n]
    if (length(variable) < 2L) return(1)
    if (length(variable) == 2L) {
        return(phyper(observed - 1L, variable[1], n - variable[1], variable[2], lower.tail = FALSE))
    }
    value <- SuperExactTest::cpsets(observed - 1L, variable, n, lower.tail = FALSE)
    if (!is.finite(value) || value < -1e-10 || value > 1 + 1e-10) stop("Invalid exact tail probability.")
    min(1, max(0, value))
}

# Recalculate eligibility for each row, including all lower-order comparisons.
# For TE analyses, first restrict CpGs, then convert each set to unique loci.
overlap_summary <- function(sets, to_unit = identity) {
    pieces <- list()
    for (degree in seq_along(sets)) {
        for (index in combn(seq_along(sets), degree, simplify = FALSE)) {
            subset <- sets[index]
            common <- Reduce(intersect, lapply(subset, "[[", "eligible"))
            n <- length(unique(to_unit(common)))
            calls <- lapply(subset, function(x) unique(to_unit(intersect(x$calls, common))))
            sizes <- lengths(calls)
            hits <- Reduce(intersect, calls)
            k <- length(hits)
            expected <- if (n && degree > 1L) n * prod(sizes / n) else NA_real_
            p <- overlap_tail(k, sizes, n)
            status <- if (!n) "no_shared_population" else if (degree == 1L) "descriptive" else
                if (any(!sizes)) "empty_call_set" else "tested"
            pieces[[length(pieces) + 1L]] <- data.frame(
                Intersections = paste(names(subset), collapse = " & "), Degree = degree,
                Shared.CpGs = length(common), Population = n, Set.sizes = paste(sizes, collapse = ","),
                Observed.Overlap = k, Expected.Overlap = expected,
                FE = if (is.finite(expected) && expected > 0) k / expected else NA_real_,
                P.value = p, Status = status, Elements = paste(sort(hits), collapse = "; "))
        }
    }
    table <- do.call(rbind, pieces)
    ok <- is.finite(table$P.value)
    table$BH.within.table <- NA_real_
    table$BH.within.table[ok] <- p.adjust(table$P.value[ok], method = "BH")
    table
}

plot_overlaps <- function(table, path, title, unit = "CpGs") {
    rows <- table[table$Degree >= 2L, ]
    svg(path, width = 13, height = max(5, nrow(rows) * 0.33 + 2))
    on.exit(dev.off())
    par(mar = c(4, 19, 4, 7), las = 1)
    y <- rev(seq_len(nrow(rows)))
    right <- max(1, rows$Observed.Overlap, rows$Expected.Overlap, na.rm = TRUE)
    plot(0, type = "n", xlim = c(0, right * 1.07), ylim = c(0.5, length(y) + 0.5),
         xlab = paste("Overlapping", unit), ylab = "", yaxt = "n", bty = "n", main = title)
    axis(2, at = y, labels = rows$Intersections, tick = FALSE, cex.axis = 0.79)
    segments(0, y, rows$Observed.Overlap, y, col = "#17827C", lwd = 6, lend = 1)
    points(rows$Expected.Overlap, y, pch = 18, col = "#A34919", cex = 1.2)
    axis(4, at = y, labels = paste0("N = ", rows$Population), tick = FALSE, cex.axis = 0.8)
    mtext("Bars show observed counts. Diamonds show expected counts. N is the eligible population for each row.",
          side = 3, line = 0.35, cex = 0.81)
}
