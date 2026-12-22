source(snakemake@input[["io"]])
source(snakemake@input[["summaries"]])
sites <- read_bed(snakemake@input[["sites"]])
sampled <- fread(file = snakemake@input[["sampled"]], header = FALSE, sep = "\t",
                 select = c(2, 3), data.table = FALSE)
# Use strand-specific cut boundaries relative to the zero-based motif start.
# PstI cuts after the fifth base on + and first on -. MspI cuts after the
# first base on + and third on -. The output intervals are half-open.
cuts <- function(strand) {
    offsets <- if (strand == "+") c(PstI = 5L, MspI = 1L) else c(PstI = 1L, MspI = 3L)
    coord <- sites$start + unname(offsets[sites$id])
    left <- which(head(sites$chr, -1L) == tail(sites$chr, -1L))
    right <- left + 1L
    if (any(coord[right] <= coord[left])) stop("Restriction sites must be sorted within a chromosome.")
    a <- if (strand == "+") left else right
    b <- if (strand == "+") right else left
    data.frame(chr = sites$chr[left], start = coord[left], end = coord[right],
               name = sprintf("%s_frag_%d_%s", sites$chr[left], left, strand),
               score = rep(0L, length(left)), strand = rep(strand, length(left)),
               type = sprintf("%s-%s", sites$id[a], sites$id[b]), size = coord[right] - coord[left])
}
fragments <- rbind(cuts("+"), cuts("-"))
fragments <- fragments[order(fragments$chr, fragments$start, fragments$end, method = "radix"), ]
write_bed(fragments, snakemake@output[["bed"]])
lengths <- list("All fragments" = fragments$size,
                "PstI-MspI fragments" = fragments$size[fragments$type == "PstI-MspI"],
                "Sequenced intervals" = if (nrow(sampled)) sampled[[2]] - sampled[[1]] else numeric())
stats <- do.call(rbind, lapply(lengths, count_summary))
fwrite(data.frame(sample = names(lengths), stats), snakemake@output[["table"]], sep = "\t", na = "NA")

svg(snakemake@output[["plot"]], width = 11, height = 5)
values <- lengths[2:3]
breaks <- seq(0, max(1, ceiling(log2(max(1, unlist(values))))), by = 0.25)
counts <- vapply(values, function(x) hist(log2(x), breaks = breaks, plot = FALSE)$counts,
                 integer(length(breaks) - 1L))
cols <- c("#136D75", "#B65122")
plot(0, type = "n", xlim = range(breaks), ylim = c(0, max(1, counts) * 1.15), xaxt = "n",
     xlab = "Length (bp, log2 scale)", ylab = "Count per bin", main = "Fragment and sampled interval lengths")
ticks <- seq(0, max(breaks), by = 2)
axis(1, at = ticks, labels = 2^ticks)
for (i in 1:2) lines(head(breaks, -1L), counts[, i], type = "s", col = cols[i], lwd = 2)
legend("topright", legend = names(values), col = cols, lwd = 2, bty = "n")
dev.off()
