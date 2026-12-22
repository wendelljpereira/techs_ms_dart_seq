# TECHS sample keys are literal IDs. Do not infer membership by substring.
library_info <- function(labels, groups, clones, tissues) {
    match <- regmatches(labels, regexec(
        "^([^_]+)_([^_]+)_([^_]+)_(ms|hp)[.]([A-Za-z0-9.-]+)$", labels))
    if (any(lengths(match) != 6L) || anyDuplicated(labels)) {
        stop("Expected distinct group_clone_tissue_enzyme.replicate columns.")
    }
    info <- as.data.frame(do.call(rbind, match)[, -1, drop = FALSE])
    names(info) <- c("group", "clone", "tissue", "enzyme", "replicate")
    rownames(info) <- labels
    if (!all(info$group %in% groups & info$clone %in% clones & info$tissue %in% tissues)) {
        stop("Unexpected group, clone or tissue in the library key.")
    }
    for (g in groups) for (cl in clones) for (t in tissues) {
        x <- info[info$group == g & info$clone == cl & info$tissue == t, ]
        pairs <- table(x$replicate, factor(x$enzyme, levels = c("ms", "hp")))
        if (nrow(pairs) < 2L || any(pairs != 1L)) {
            stop("Expected paired MspI and HpaII libraries for at least two biological replicates in ",
                 paste(g, cl, t, sep = "_"))
        }
    }
    info
}

average_technical <- function(counts, technical, groups, clones, tissues) {
    labels <- names(counts)[-1]
    # group, biological replicate, clone, tissue, enzyme, optional technical suffix
    parts <- regmatches(labels, regexec(
        "^([^_]+)_([A-Za-z0-9.-]+)_([^_]+)_([^_]+)_(ms|hp)([0-9]+|[._-][A-Za-z0-9._-]+)?$", labels))
    if (any(lengths(parts) != 7L)) {
        stop("Expected group_replicate_clone_tissue_enzyme labels, optionally with a technical suffix. Check ",
             paste(labels[lengths(parts) != 7L], collapse = ", "))
    }
    key <- do.call(rbind, parts)
    ids <- paste(key[, 2], key[, 3], key[, 4], key[, 5], key[, 6], sep = "_")
    size <- table(ids)
    if (anyDuplicated(technical) || any(size > 2L) ||
        !setequal(technical, names(size)[size == 2L])) {
        stop("Each configured technical replicate must occur exactly twice. Check the library key and config.")
    }
    correlations <- data.frame(sample_name = technical, Pearson_corr = rep(NA_real_, length(technical)))
    merged <- counts[1L]
    audit <- data.frame(library = labels, biological_sample = ids,
                        column = paste(key[, 2], key[, 4], key[, 5],
                                       paste(key[, 6], key[, 3], sep = "."), sep = "_"))
    for (id in unique(ids)) {
        idx <- which(ids == id)
        x <- counts[[idx[1] + 1L]]
        if (length(idx) == 2L) {
            y <- counts[[idx[2] + 1L]]
            if (length(x) > 1L && sd(x) > 0 && sd(y) > 0) {
                correlations$Pearson_corr[match(id, technical)] <- cor(x, y)
            }
            x <- round((as.numeric(x) + y) / 2)
        }
        merged[[audit$column[idx[1]]]] <- x
    }
    library_info(names(merged)[-1], groups, clones, tissues)
    list(counts = merged, correlations = correlations, audit = audit)
}

# Require positive MspI counts in every biological replicate of the selected tissue.
positive_sets <- function(counts) {
    lapply(counts[-1], function(x) counts$Geneid[x > 0L])
}

intersections <- function(positive, info, groups, clones, tissues) {
    select <- function(t, g = groups, cl = clones) {
        keep <- info$tissue == t & info$group %in% g & info$clone %in% cl & info$enzyme == "ms"
        Reduce(intersect, positive[rownames(info)[keep]])
    }
    sample_sets <- group_sets <- all_sets <- list()
    for (cl in clones) for (t in tissues) sample_sets[[paste(cl, t, sep = "_")]] <- select(t, cl = cl)
    for (g in groups) for (t in tissues) group_sets[[paste("group", g, t, sep = "_")]] <- select(t, g = g)
    for (t in tissues) all_sets[[paste0("all_", t)]] <- select(t)
    list(samples = sample_sets, groups = group_sets, tissue = all_sets)
}
