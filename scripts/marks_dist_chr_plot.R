source(snakemake@input[["io"]])
# The sampled fragment file contains a BED6 interval plus the matched motif.
sizes <- Biostrings::fasta.seqlengths(snakemake@input[["reference"]], seqtype = "DNA")
names(sizes) <- sub("[[:space:]].*$", "", names(sizes))
input <- snakemake@input[["sampled"]]
if (file.size(input)) {
    fragments <- fread(file = input, header = FALSE, select = 1:3, sep = "\t",
                       colClasses = list(character = 1), data.table = FALSE)
} else {
    fragments <- data.frame(V1 = character(), V2 = integer(), V3 = integer())
}
if (!all(fragments$V1 %in% names(sizes))) stop("Unknown reference sequence in sampled intervals.")
by_chr <- split(seq_len(nrow(fragments)), fragments$V1)
windows <- lapply(names(sizes), function(chr) {
    if (sizes[[chr]] == 0L) return(NULL)
    start <- seq(0L, sizes[[chr]] - 1L, by = 250000L)
    end <- pmin(start + 250000L, sizes[[chr]])
    rows <- by_chr[[chr]]
    n <- findInterval(end - 1L, sort(fragments$V2[rows])) -
         findInterval(start, sort(fragments$V3[rows]))
    data.frame(chr = chr, start = start, end = end, intervals = n)
})
counts <- rbindlist(windows)
fwrite(counts, snakemake@output[["windows"]], sep = "\t")
display <- grep("^Chr[0-9]+$", names(sizes), value = TRUE)
if (!length(display)) display <- head(names(sort(sizes, decreasing = TRUE)), 11L)
png(snakemake@output[["plot"]], width = 1900, height = 300 + 220 * length(display), res = 145)
par(mfrow = c(length(display), 1), mar = c(1.8, 6.8, 0.5, 0.5), oma = c(2, 0, 3, 0), las = 1)
for (id in display) {
    row <- counts[counts$chr == id, ]
    plot(row$start / 1e6, row$intervals, type = "h", xlim = c(0, max(sizes[display]) / 1e6),
         ylim = c(0, max(1L, counts$intervals)), xlab = "", ylab = "", lwd = 2, col = "#136D75")
    mtext(id, side = 2, line = 4, las = 1)
}
mtext("Sampled intervals overlapping each 250 kb window", side = 3, outer = TRUE, font = 2)
mtext("Position (Mb)", side = 1, outer = TRUE)
dev.off()
