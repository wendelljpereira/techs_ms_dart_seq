source(snakemake@input[["io"]])
source(snakemake@input[["design"]])
source(snakemake@input[["models"]])
suppressPackageStartupMessages(library(DESeq2))

fit_deseq <- function(counts, enzyme) {
    metadata <- data.frame(condition = enzyme, row.names = colnames(counts))
    dataset <- DESeqDataSetFromMatrix(counts, metadata, design = ~ condition)
    tab <- results(DESeq(dataset), contrast = c("condition", "ms", "hp"))
    list(ids = rownames(tab), fdr = tab$padj, log2fc = tab$log2FoldChange)
}

run_models(snakemake, fit_deseq)
