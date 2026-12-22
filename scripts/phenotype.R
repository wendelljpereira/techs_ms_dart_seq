# Descriptive summaries only. The study scripts do not provide a key for
# pairing observations across environments or distinct genotypes.
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
setDTthreads(1)
traits <- c(Volume = "Volume (m³)", Total_height = "Height (m)", DBH = "DBH (cm)")
columns <- c("date_for_measurement", "Throughfall_exclusion", "Site", "Clone", names(traits))
raw <- fread(file = snakemake@input[["measurements"]], sep = ",", colClasses = "character",
             na.strings = c("", "NA"), encoding = "UTF-8")
if (!all(columns %in% names(raw))) stop("Missing tree measurement columns.")
clones <- snakemake@params[["clones"]]
raw[, Clone := trimws(Clone)]
raw <- raw[date_for_measurement %in% "10/1/15" & Throughfall_exclusion %in% "Não" & Clone %in% clones]
sites <- unique(raw$Site)
if (length(sites) != 2L || !"30" %in% sites || anyNA(sites)) {
    stop("Expected the two TECHS sites, including dry site 30, after filtering.")
}
site_ids <- c("Dry (MG)" = "30", "Wet (PR)" = setdiff(sites, "30"))
records <- melt(raw, id.vars = c("Clone", "Site"), measure.vars = names(traits),
                variable.name = "trait", value.name = "measurement", variable.factor = FALSE)
records[, value := suppressWarnings(as.numeric(measurement))]
if (records[!is.na(measurement) & !is.finite(value), .N]) stop("Non-numeric growth measurement.")
records[, location := names(site_ids)[match(Site, site_ids)]]

summaries <- list()
for (trait_name in names(traits)) for (clone_name in clones) for (place in names(site_ids)) {
    values <- records[trait == trait_name & Clone == clone_name & location == place, value]
    observed <- values[is.finite(values)]
    q <- quantile(observed, c(0, 0.25, 0.5, 0.75, 1), names = FALSE)
    summaries[[length(summaries) + 1L]] <- data.frame(
        trait = trait_name, clone = clone_name, location = place, site = unname(site_ids[place]),
        n = length(observed), missing = length(values) - length(observed),
        mean = if (length(observed)) mean(observed) else NA_real_, sd = sd(observed),
        min = q[1], q1 = q[2], median = q[3], q3 = q[4], max = q[5])
}
fwrite(rbindlist(summaries), snakemake@output[["summary"]], sep = "\t", na = "NA")
records[, Clone := factor(Clone, levels = clones)]
records[, trait := factor(trait, levels = names(traits), labels = traits)]
records[, location := factor(location, levels = names(site_ids))]
draw <- function(between, path) {
    plot <- if (between) {
        ggplot(records, aes(location, value, fill = location)) +
            facet_grid(trait ~ Clone, scales = "free_y", drop = FALSE) +
            labs(title = "Growth traits by location for each clone")
    } else {
        ggplot(records, aes(Clone, value, fill = location)) +
            facet_grid(trait ~ location, scales = "free_y", drop = FALSE) +
            labs(title = "Growth traits by clone within each location")
    }
    plot <- plot + geom_boxplot(outlier.shape = NA, na.rm = TRUE, width = 0.56, alpha = 0.65) +
        geom_point(position = position_jitter(width = 0.13, height = 0, seed = 37),
                   na.rm = TRUE, size = 0.9, alpha = 0.55) +
        scale_fill_manual(values = c("Dry (MG)" = "#BC7534", "Wet (PR)" = "#176866")) +
        scale_x_discrete(drop = FALSE) +
        labs(x = NULL, y = NULL, caption = "Each point is an observed measurement. See the summary table for sample counts.") +
        theme_minimal(base_size = 12) + theme(legend.position = "none", panel.grid.major.x = element_blank())
    svg(path, width = if (between) 16 else 11, height = 9)
    on.exit(dev.off())
    print(plot)
}
draw(TRUE, snakemake@output[["charts"]][1])
draw(FALSE, snakemake@output[["charts"]][2])
