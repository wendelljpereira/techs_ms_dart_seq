counts <- read.delim(snakemake@input[[1]])
svg(snakemake@output[[1]], width = 10, height = 6)
par(mar = c(6, 5, 4, 1))
values <- t(as.matrix(counts[c("MG_only", "both", "PR_only")]))
barplot(values, names.arg = paste(counts$clone, counts$tissue), las = 2,
        col = c("#16656C", "#AFC9DD", "#B65122"), border = NA,
        ylab = "Called sites", main = "Methylation calls among sites eligible at both locations",
        ylim = c(0, max(1, colSums(values)) * 1.25))
legend("top", fill = c("#16656C", "#AFC9DD", "#B65122"), bty = "n",
       legend = c("MG only", "Shared", "PR only"), horiz = TRUE)
dev.off()
