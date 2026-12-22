count_summary <- function(x) {
    n <- length(x)
    avg <- if (n) mean(x) else NA_real_
    std <- sd(x)
    error <- if (n > 1L) std / sqrt(n) else NA_real_
    margin <- if (n > 1L) qt(0.975, n - 1L) * error else NA_real_
    q <- quantile(x, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
    data.frame(n = n, mean = avg, IC95inf = avg - margin, IC95sup = avg + margin,
               var = var(x), std.dev. = std, std.err. = error,
               CV = if (n && avg != 0) 100 * std / avg else NA_real_,
               min = q[1], max = q[5], Q1 = q[2], median = q[3], Q3 = q[4], sum.y. = sum(x))
}

# Apply the global tissue intersection and then each local MspI depth threshold.
# The callback keeps the fitted DESeq2 contrast separate from output bookkeeping.
run_models <- function(job, fit) {
    p <- job@params
    counts <- read_counts(job@input[["counts"]], ",")
    info <- library_info(names(counts)[-1], p[["groups"]], p[["clones"]], p[["tissues"]])
    matrix <- as.matrix(counts[-1])
    rownames(matrix) <- counts$Geneid
    shared <- list()
    for (t in p[["tissues"]]) {
        sets <- read_groups(job@input[[t]])
        if (!identical(names(sets), paste0("all_", t)) ||
            !all(sets[[1]] %in% counts$Geneid)) {
            stop("Invalid intersection for ", t)
        }
        shared[[t]] <- counts$Geneid %in% sets[[1]]
    }

    audit <- list()
    for (i in seq_along(p[["groups"]])) {
        g <- p[["groups"]][i]
        hits <- eligible <- statistics <- list()
        for (cl in p[["clones"]]) for (t in p[["tissues"]]) {
            group <- paste(cl, t, sep = "_")
            key <- paste(g, group, sep = "_")
            selected <- info$group == g & info$clone == cl & info$tissue == t
            enzyme <- factor(info$enzyme[selected], levels = c("hp", "ms"))
            x <- matrix[shared[[t]], selected, drop = FALSE]
            depth <- rowMeans(x[, enzyme == "ms", drop = FALSE])
            x <- x[depth >= p[["min_msp"]], , drop = FALSE]
            message(key, ": ", nrow(x), " tags passed both filters")
            writeLines(as.character(rownames(x)), job@output[["passed"]][length(audit) + 1L])

            ids <- tested <- character()
            if (nrow(x)) {
                if (any(colSums(x) == 0)) stop("Zero-total library after filtering in ", key)
                result <- fit(x, enzyme)
                if (anyDuplicated(result$ids) || !setequal(result$ids, rownames(x))) {
                    stop("Model returned unexpected tag IDs in ", key)
                }
                estimable <- is.finite(result$fdr) & is.finite(result$log2fc)
                tested <- result$ids[estimable]
                keep <- estimable & result$fdr <= p[["fdr"]] & result$log2fc >= p[["log_fc"]]
                ids <- result$ids[keep]
            }
            hits[[group]] <- ids
            eligible[[group]] <- tested
            audit[[key]] <- data.frame(group = g, clone = cl, tissue = t,
                tissue_intersection = sum(shared[[t]]), passed_depth = nrow(x),
                eligible_tags = length(tested), called_tags = length(ids))
            statistics[[group]] <- do.call(rbind, lapply(colnames(x), function(name) {
                data.frame(sample = name, count_summary(x[ids, name]))
            }))
        }
        write_groups(hits, job@output[["marks"]][i])
        write_groups(eligible, job@output[["eligible"]][i])
        fwrite(do.call(rbind, statistics), job@output[["statistics"]][i], sep = "\t", na = "NA")
    }
    fwrite(do.call(rbind, audit), job@output[["audit"]], sep = "\t")
}
