# Exact threshold boundaries, missing statistics and comparison populations.
source("workflow_io.R")
source("study_design.R")
source("study_models.R")
source("site_sets.R")

check_error <- function(x) stopifnot(inherits(try(force(x), silent = TRUE), "try-error"))
setClass("ModelJob", slots = c(input = "list", output = "list", params = "list"))
groups <- c("2", "3")
tissues <- c("leaf", "wood")
labels <- unlist(lapply(groups, function(g) unlist(lapply(tissues, function(t) {
    paste(g, "A1", t, c("hp.1", "hp.2", "ms.1", "ms.2"), sep = "_")
}))))
ids <- c("below", "boundary", "missing_fdr", "missing_effect", "negative", "wood_only")
example <- matrix(c(90, 90, 2, 2, 0, 0, 2, 4, 5, 5, 3, 3, 1, 1, 5, 5,
                    20, 20, 5, 5, 1, 1, 9, 9), nrow = length(ids), byrow = TRUE)
x <- do.call(cbind, rep(list(example), 4L))
dimnames(x) <- list(ids, labels)
x["wood_only", "2_A1_leaf_ms.1"] <- 0
x[, 15:16] <- 1L
counts <- data.frame(Geneid = ids, x, check.names = FALSE)
info <- library_info(labels, groups, "A1", tissues)
check_error(library_info(labels[-1], groups, "A1", tissues))
check_error(library_info(c(labels, labels[1]), groups, "A1", tissues))
sets <- intersections(positive_sets(counts), info, groups, "A1", tissues)
stopifnot(identical(sets$tissue$all_leaf, ids[-6]), identical(sets$tissue$all_wood, ids))
files <- function(n) replicate(n, tempfile())
job <- new("ModelJob", input = list(counts = tempfile(), leaf = tempfile(), wood = tempfile()),
           params = list(tissues = tissues, groups = groups, clones = "A1",
                         min_msp = 3, fdr = 0.05, log_fc = 2),
           output = list(marks = files(2), eligible = files(2), statistics = files(2),
                         audit = tempfile(), passed = files(4)))
for (t in tissues) write_groups(sets$tissue[paste0("all_", t)], job@input[[t]])
fwrite(counts, job@input$counts, sep = ",")
mock <- function(x, enzyme) {
    stopifnot(!"below" %in% rownames(x), identical(as.character(enzyme), c("hp", "hp", "ms", "ms")))
    rows <- match(rownames(x), ids)
    list(ids = rownames(x), log2fc = c(NA, 2, 8, NA, -5, 5)[rows], fdr = c(NA, 0.05, NA, 0, 0, 0)[rows])
}
run_models(job, mock)
hits <- lapply(job@output$marks, read_groups)
tested <- lapply(job@output$eligible, read_groups)
stopifnot(identical(hits[[1]]$A1_leaf, "boundary"), identical(hits[[1]]$A1_wood, c("boundary", "wood_only")),
          identical(hits[[2]]$A1_leaf, "boundary"), !length(hits[[2]]$A1_wood),
          identical(tested[[1]]$A1_leaf, c("boundary", "negative")), !length(tested[[2]]$A1_wood),
          identical(readLines(job@output$passed[1]), ids[2:5]), file.size(job@output$passed[4]) == 0L,
          count_summary(c(4, 4))$IC95inf == 4, is.na(count_summary(3)$IC95inf),
          is.na(count_summary(numeric())$mean))
job@input$wood <- job@input$leaf
check_error(run_models(job, mock))

lookup <- site_lookup(data.frame(id = c("tag1|tag11|tag12", "tag2", "tag1|tag11|tag12"),
                                 strand = c("+", "+", "-")))
stopifnot(identical(as_sites(c("tag1", "tag11", "tag12"), lookup), "tag1|tag11|tag12"))
check_error(as_sites("missing", lookup))
check_error(site_set("ok", "missing"))
a <- site_set(letters[1:6], c("a", "b", "c"))
b <- site_set(letters[2:7], c("c", "d", "g"))
cset <- site_set(letters[2:5], c("c", "d"))
pair <- location_sets(a, b)
stopifnot(identical(pair$unique_MG$calls, "b"), identical(pair$unique_PR$calls, "d"),
          identical(pair$intersect_MG_PR$calls, "c"))
summary <- overlap_summary(list(A = a, B = b, C = cset))
ab <- summary[summary$Intersections == "A & B", ]
abc <- summary[summary$Degree == 3, ]
stopifnot(ab$Population == 5, abc$Population == 4, ab$Set.sizes == "2,2",
          ab$Observed.Overlap == 1, abc$Observed.Overlap == 1)
# Enumerate all selections on a four-site background independently of the package.
possible <- combn(letters[2:5], 2, simplify = FALSE)
examples <- expand.grid(a = 1:6, b = 1:6, c = 1:6)
exact <- mean(apply(examples, 1, function(i) length(Reduce(intersect, possible[i])) >= 1L))
stopifnot(abs(abc$P.value - exact) < 1e-10, abs(ab$P.value - 0.7) < 1e-10)
disjoint <- overlap_summary(list(A = a, D = site_set("z", "z")))
empty <- overlap_summary(list(A = a, E = site_set(letters[1:6], character())))
stopifnot(disjoint$Status[3] == "no_shared_population", is.na(disjoint$P.value[3]),
          empty$Status[3] == "empty_call_set", is.na(empty$P.value[3]))
cat("Threshold, tissue, group, shared population and exact probability tests passed.\n")
