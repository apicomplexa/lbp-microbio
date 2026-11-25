source("workflow/scripts/association_summary_utils.R")
# feature ids stay strings: KEGG ids such as "00010" lose their leading zeros otherwise
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(feature = "character"))
}
write_tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)

bundle <- readRDS(snakemake@input$bundle)
runs <- unlist(snakemake@params$runs)
markers <- unlist(snakemake@params$markers)
deseq2 <- do.call(rbind, lapply(snakemake@input$deseq2, read_tsv))
# expand() uses marker as the outer loop and run as the inner loop.
run_names <- rep(runs, times = length(markers))
maaslin2 <- do.call(
  rbind,
  Map(function(path, run) cbind(run = run, read_tsv(path)), snakemake@input$maaslin2, run_names)
)
result <- association_consensus(deseq2, maaslin2, runs, snakemake@params$alpha)
pairs <- result$pairs
pairs$marker_label <- unname(bundle$labels[pairs$marker])
feature_type <- snakemake@params$feature_type
label_column <- snakemake@params$label_column
prefix <- tolower(feature_type)
# Readable feature names (e.g. KEGG pathway names); the feature id otherwise
feature_labels <- function(ids) {
  if (is.null(label_column) || !label_column %in% names(bundle$annotation)) {
    return(ids)
  }
  labels <- bundle$annotation[[label_column]][match(ids, rownames(bundle$annotation))]
  ifelse(is.na(labels), ids, labels)
}
pairs$feature_label <- feature_labels(pairs$feature)
pairs$source <- paste0(prefix, ":", pairs$feature)
pairs$target <- paste0("marker:", pairs$marker)
edges <- pairs[pairs$confirmed, , drop = FALSE]
edges <- edges[order(edges$q_global, -abs(edges$log2FoldChange)), , drop = FALSE]
features <- colnames(bundle$counts)
nodes <- rbind(
  data.frame(
    id = paste0(prefix, ":", features),
    type = feature_type,
    name = features,
    label = feature_labels(features)
  ),
  data.frame(id = paste0("marker:", markers), type = "Marker", name = markers, label = unname(bundle$labels[markers]))
)
degree <- table(c(edges$source, edges$target))
nodes$degree <- as.integer(degree[match(nodes$id, names(degree))])
nodes$degree[is.na(nodes$degree)] <- 0L
counts <- do.call(
  rbind,
  lapply(c("DESeq2", runs), function(run) {
    current <- if (run == "DESeq2") result$deseq2 else result$maaslin2[result$maaslin2$run == run, ]
    pvalue <- if (run == "DESeq2") current$pvalue else current$pval
    data.frame(
      method = run,
      n_tests = nrow(current),
      n_finite = sum(is.finite(pvalue)),
      n_failed = sum(!is.finite(pvalue)),
      n_significant = sum(current$q_global < snakemake@params$alpha, na.rm = TRUE)
    )
  })
)
write_tsv(result$deseq2, snakemake@output$deseq2)
write_tsv(result$maaslin2, snakemake@output$maaslin2)
write_tsv(pairs, snakemake@output$pairs)
write_tsv(edges, snakemake@output$edges)
write_tsv(nodes, snakemake@output$nodes)
write_tsv(counts, snakemake@output$counts)
