# Keep the TECHS growth observations and methylation rows paired by explicit
# clone and site identifiers. These helpers can be tested without the app data.
prepare_lfmm <- function(trees, marks, clones, traits, scale_traits, selection) {
    traits_available <- c("Volume", "Total_height", "DBH")
    measured <- c(traits_available, "Stem_dry_mass", "Height_bottom_live_crown")
    if (!length(traits) || anyDuplicated(traits) || !all(traits %in% traits_available)) {
        stop("Select at least one growth trait.")
    }
    if (!is.logical(scale_traits) || length(scale_traits) != 1L || is.na(scale_traits)) {
        stop("Choose one scaling setting.")
    }
    trees <- as.data.frame(trees)
    marks <- as.data.frame(marks)
    if (!all(c("Clone", "Site", "date_for_measurement", "Throughfall_exclusion", measured) %in% names(trees)) ||
        !all(c("clones", "site") %in% names(marks)) || anyDuplicated(names(marks))) {
        stop("Expected TECHS tree and methylation columns with unique names.")
    }
    if (!all(vapply(trees[measured], is.numeric, logical(1)))) stop("Growth measurements must be numeric.")
    trees$Clone <- trimws(as.character(trees$Clone))
    trees$Site <- trimws(as.character(trees$Site))
    marks$clones <- trimws(as.character(marks$clones))
    marks$site <- trimws(as.character(marks$site))
    # Retain the study's complete-case filter across all five measurements.
    selected <- trees$Clone %in% clones & trees$date_for_measurement %in% "10/1/15" &
        trees$Throughfall_exclusion %in% "Não" & complete.cases(trees[c("Site", measured)]) &
        nzchar(trees$Site)
    trees <- trees[selected, , drop = FALSE]
    marks <- marks[marks$clones %in% clones, , drop = FALSE]
    sites <- sort(unique(trees$Site))
    if (length(sites) != 2L || !"30" %in% sites) {
        stop("Expected the two TECHS sites, including dry site 30.")
    }

    # Site 30 is dry (MG). Match literal identifiers and reject stale or
    # incomplete tables before calculating the phenotype means.
    key <- function(clone, site) paste(clone, site, sep = "/")
    target <- as.vector(outer(sites, clones, function(s, cl) key(cl, s)))
    tree_ids <- key(trees$Clone, trees$Site)
    mark_ids <- key(marks$clones, marks$site)
    if (anyDuplicated(mark_ids) || !setequal(mark_ids, target) || !setequal(tree_ids, target)) {
        stop("Each clone needs complete growth observations and one methylation row at each matching site.")
    }
    values <- trees[traits]
    phenotype <- t(vapply(target, function(id) colMeans(values[tree_ids == id, , drop = FALSE]),
                          numeric(length(traits))))
    # vapply simplifies a single selected trait to a vector.
    phenotype <- matrix(phenotype, nrow = length(target), dimnames = list(target, traits))
    if (any(!is.finite(phenotype))) stop("Growth trait means must be finite.")
    if (scale_traits) {
        if (any(apply(phenotype, 2L, sd) == 0)) stop("A constant growth trait cannot be scaled.")
        phenotype <- scale(phenotype, center = TRUE, scale = TRUE)
    }
    marks <- marks[match(target, mark_ids), , drop = FALSE]
    rownames(marks) <- target
    columns <- setdiff(names(marks), c("clones", "site"))
    if (!length(columns) || !all(vapply(marks[columns], function(x) all(x %in% c(0, 1)), logical(1)))) {
        stop("Expected complete binary methylation values.")
    }
    marks[columns] <- lapply(marks[columns], function(x) as.numeric(as.character(x)))
    if (identical(selection, "methy_true")) {
        columns <- columns[colSums(marks[columns]) > 0]
    } else if (!identical(selection, "all")) {
        stop("Choose a methylation site set.")
    }
    if (!length(columns)) stop("No methylation sites remain after selection.")
    list(phenotype = phenotype, epigenotype = marks[c("clones", "site", columns)])
}

location_status <- function(marks, sites) {
    if (!all(sites %in% names(marks))) stop("An association refers to an unknown methylation site.")
    rows <- lapply(unique(marks$clones), function(clone) {
        idx <- marks$clones == clone
        dry <- unlist(marks[idx & marks$site == "30", sites, drop = FALSE], use.names = FALSE)
        wet <- unlist(marks[idx & marks$site != "30", sites, drop = FALSE], use.names = FALSE)
        classes <- c("Unmethylated in both localities", "Methylated only in Wet (PR)",
                     "Methylated only in Dry (MG)", "Methylated in both localities")
        data.frame("MSD-site" = sites, clone = rep(clone, length(sites)),
                   class = classes[1L + wet + 2L * dry], check.names = FALSE)
    })
    do.call(rbind, rows)
}

lfmm_probabilities <- function(p, ids, traits) {
    if (is.null(dim(p)) && length(traits) == 1L) p <- matrix(p, ncol = 1L, dimnames = list(names(p), traits))
    if (!identical(dim(p), c(length(ids), length(traits)))) stop("Unexpected dimensions of LFMM results.")
    if (!is.null(rownames(p))) {
        if (!setequal(rownames(p), ids)) stop("Unexpected site names in LFMM results.")
        p <- p[ids, , drop = FALSE]
    }
    if (!is.null(colnames(p))) {
        if (!setequal(colnames(p), traits)) stop("Unexpected growth traits in LFMM results.")
        p <- p[, traits, drop = FALSE]
    }
    colnames(p) <- paste0("p-value.", traits)
    data.frame("MSD-methylated" = ids, p, check.names = FALSE, row.names = NULL)
}
