source(snakemake@input[["io"]])
source(snakemake@input[["context"]])
p <- snakemake@params
cache <- snakemake@input[["cache"]]
if (length(cache)) {
    # Load only a trusted local study cache and keep its names out of the job.
    local_cache <- new.env(parent = emptyenv())
    load(cache[[1L]], envir = local_cache)
    biomart_annot <- local_cache$biomart_annot
} else {
    if (!requireNamespace("biomaRt", quietly = TRUE)) {
        stop("Supply the study's BioMart cache or install biomaRt for a live BioMart query.")
    }
    if (p[["listed"]] == "yes") {
        mart <- biomaRt::useMart(p[["name"]], dataset = p[["dataset"]])
    } else {
        mart <- methods::new("Mart", biomart = p[["name"]], vschema = p[["schema"]], host = p[["host"]])
        mart <- biomaRt::useDataset(p[["dataset"]], mart = mart)
    }
    attributes <- c("gene_name1", "gene_description", "go_id", "go_desc",
                    "kegg_enzyme_id", "kegg_enzyme_desc")
    if (!all(attributes %in% biomaRt::listAttributes(mart)$name) ||
        !"gene_name1" %in% biomaRt::listFilters(mart)$name) {
        stop("The configured service no longer exposes the expected gene_name1 schema. Supply a compatible cache.")
    }
    genes <- context_rows(snakemake@input[["genes"]], 9L)
    biomart_annot <- biomaRt::getBM(attributes = attributes, filters = "gene_name1",
                                   values = unique(gene_names(genes$V9)), mart = mart)
}
if (!is.data.frame(biomart_annot) || !"gene_name1" %in% names(biomart_annot)) {
    stop("Expected the BioMart data frame biomart_annot with a gene_name1 column.")
}
collapse <- function(x) paste(unique(x[!is.na(x) & nzchar(x)]), collapse = ", ")
data <- as.data.table(biomart_annot)[, lapply(.SD, collapse), by = gene_name1]
fwrite(data, snakemake@output[[1]], sep = "\t", na = "")
