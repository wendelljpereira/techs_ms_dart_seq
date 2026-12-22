# Uses only generated data. The base-R checks do not start the Shiny app.
source("../shiny/lfmm_inputs.R")
check_error <- function(x) stopifnot(inherits(try(force(x), silent = TRUE), "try-error"))
set.seed(455)
clones <- c("A1", "B2", "D4", "E5", "Q8")
trees <- expand.grid(Clone = clones, Site = c(30, 42), tree = 1:3, stringsAsFactors = FALSE)
trees$date_for_measurement <- "10/1/15"
trees$Throughfall_exclusion <- "Não"
traits <- c("Volume", "DBH", "Total_height")
for (trait in c(traits, "Stem_dry_mass", "Height_bottom_live_crown")) {
    trees[[trait]] <- runif(nrow(trees), 1, 100)
}
trees$DBH[1] <- NA_real_
trees$Volume[1] <- 1e6
trees$Throughfall_exclusion[2] <- "Sim"
trees$date_for_measurement[3] <- "11/1/15"

marks <- expand.grid(clones = rev(clones), site = c("42", "30"), stringsAsFactors = FALSE)
for (i in 1:120) {
    marks[[paste0("tag_", i)]] <- sample(c(0, 1, rbinom(8, 1, 0.5)))
}
marks$absent <- 0
marks$dry <- as.integer(marks$site == "30")
marks$wet <- 1L - marks$dry
marks <- marks[sample(nrow(marks)), ]
prepare <- function(x = trees, y = marks, selected = traits, scaled = FALSE, mode = "methy_true") {
    prepare_lfmm(x, y, clones, selected, scaled, mode)
}
raw <- prepare()
stopifnot(identical(dim(raw$phenotype), c(10L, 3L)),
          identical(rownames(raw$phenotype), rownames(raw$epigenotype)),
          identical(rownames(raw$phenotype), paste(raw$epigenotype$clones, raw$epigenotype$site, sep = "/")),
          raw$phenotype["A1/30", "Volume"] == mean(trees$Volume[c(11, 21)]),
          raw$phenotype["B2/30", "DBH"] == mean(trees$DBH[c(12, 22)]),
          raw$phenotype["D4/30", "Total_height"] == mean(trees$Total_height[c(13, 23)]),
          !"absent" %in% names(raw$epigenotype),
          "absent" %in% names(prepare(mode = "all")$epigenotype),
          identical(prepare(y = marks[10:1, ]), raw),
          identical(dim(prepare(selected = "DBH")$phenotype), c(10L, 1L)),
          isTRUE(all.equal(prepare(scaled = TRUE)$phenotype, scale(raw$phenotype))))
check_error(prepare(y = marks[-1, ]))
check_error(prepare(y = rbind(marks, marks[1, ])))
check_error(prepare(y = transform(marks, site = ifelse(site == "42", "43", site))))
check_error(prepare(y = transform(marks, dry = NA_real_)))
check_error(prepare(x = transform(trees, DBH = NA_real_)))
check_error(prepare(x = transform(trees, DBH = 1), scaled = TRUE))
check_error(prepare(selected = character()))
check_error(prepare(scaled = c(TRUE, FALSE)))
check_error(prepare(scaled = NULL))
status <- location_status(marks, c("wet", "dry"))
stopifnot(nrow(status) == 10L, all(status$class[status[[1]] == "wet"] == "Methylated only in Wet (PR)"),
          all(status$class[status[[1]] == "dry"] == "Methylated only in Dry (MG)"),
          nrow(location_status(marks, character())) == 0L)
fake <- matrix(1:6 / 10, 2, dimnames = list(c("a", "b"), traits))
table <- lfmm_probabilities(fake[2:1, 3:1], c("a", "b"), traits)
stopifnot(table[["p-value.Volume"]][1] == 0.1, table[["p-value.DBH"]][2] == 0.4,
          identical(names(lfmm_probabilities(fake[, 2], c("a", "b"), "DBH")), c("MSD-methylated", "p-value.DBH")))
check_error(lfmm_probabilities(fake, c("x", "b"), traits))
cat("Growth and methylation input tests passed.\n")

# Explicit opt-in to exercise the same ridge model and calibration as the app.
if ("--model" %in% commandArgs(trailingOnly = TRUE)) {
    for (selected in list("DBH", traits)) for (scaled in c(TRUE, FALSE)) {
        dat <- prepare(selected = selected, scaled = scaled)
        x <- dat$phenotype
        y <- as.matrix(dat$epigenotype[, -c(1, 2), drop = FALSE])
        fit <- lfmm::lfmm_ridge(Y = y, X = x, K = 2)
        pv <- lfmm::lfmm_test(Y = y, X = x, lfmm = fit, calibrate = "gif")
        table <- lfmm_probabilities(pv$calibrated.pvalue, colnames(y), colnames(x))
        stopifnot(identical(table[[1]], colnames(y)), identical(names(table)[-1], paste0("p-value.", selected)),
                  all(vapply(table[-1], function(col) all(is.finite(col) & col >= 0 & col <= 1), logical(1))))
    }
    cat("Single and multiple trait LFMM tests passed with both scaling settings.\n")
}
