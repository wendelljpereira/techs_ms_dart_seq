source(snakemake@input[["io"]])
source(snakemake@input[["context"]])
read_annotation <- function(path, fields) {
    x <- fread(file = path, header = TRUE, colClasses = "character", check.names = FALSE)
    if (!all(fields %in% names(x))) stop("Missing annotation columns in ", path, ": ",
                                        paste(setdiff(fields, names(x)), collapse = ", "))
    x[, ..fields]
}
blast_fields <- c("Sequence.Name", "Sequence.Description", "Annotation.GO.ID", "Annotation.GO.Term",
                  "Enzyme.Code", "Enzyme.Name", "InterPro.Name", "InterPro.GO.ID", "InterPro.GO.Term")
mart_fields <- c("gene_name1", "gene_description", "go_id", "go_desc", "kegg_enzyme_id", "kegg_enzyme_desc")
blast <- read_annotation(snakemake@input[["blast"]], blast_fields)
mart <- read_annotation(snakemake@input[["mart"]], mart_fields)
blast$Enzyme.Code <- gsub("EC:", "", blast$Enzyme.Code, fixed = TRUE)
# Remove only missing values. A literal "NA" inside a description such as
# "DNA binding" must survive the merge.
combine <- function(values) {
    tokens <- trimws(unlist(strsplit(values[!is.na(values)], ";", fixed = TRUE), use.names = FALSE))
    paste(unique(tokens[nzchar(tokens) & tokens != "NA"]), collapse = ";")
}
setnames(mart, c("gene_name", "gene_description_merged", "go_id_merged", "go_term_merged",
                 "kegg_enzyme_id_merged", "kegg_enzyme_desc_merged"))
setnames(blast, c(names(mart), blast_fields[7:9]))
for (column in names(mart)[3:6]) {
    set(mart, j = column, value = gsub(", ", ";", mart[[column]], fixed = TRUE))
}
annotations <- rbindlist(list(mart, blast), use.names = TRUE, fill = TRUE)
annotations <- annotations[, lapply(.SD, combine), by = gene_name]

# closest -s -D b produces BED6, GFF3 and a signed distance in bases.
# A missing strand match has a placeholder chromosome. It is not a gene
# one base upstream. Retain all tied nearest genes, including overlaps.
hits <- context_rows(snakemake@input[["distance"]], 16L)
hits <- hits[hits$V7 != ".", , drop = FALSE]
distance <- as.numeric(hits$V16)
if (any(!is.finite(distance))) stop("Invalid distance to gene.")
near <- data.table(chromosome = hits$V1, gene_name = gene_names(hits$V15), locus = hits$V4,
                   distance = distance)
if (nrow(near)) near <- near[, .SD[abs(distance) == min(abs(distance))], by = locus]
near[, position_to_gene := ifelse(distance < 0, "upstream", ifelse(distance > 0, "downstream", "overlapping"))]
near[, "distance_to_gene(kb)" := abs(distance) / 1000]
near[, distance := NULL]
out <- merge(unique(near), annotations, by = "gene_name", all.x = TRUE)
setcolorder(out, c("chromosome", "gene_name", "locus", "distance_to_gene(kb)", "position_to_gene"))
fwrite(out, snakemake@output[[1]], sep = "\t", na = "")
