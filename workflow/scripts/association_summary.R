source("workflow/scripts/association_summary_utils.R")
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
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
pairs$source <- paste0("genus:", pairs$feature)
pairs$target <- paste0("marker:", pairs$marker)
edges <- pairs[pairs$confirmed, , drop = FALSE]
edges <- edges[order(edges$q_global, -abs(edges$log2FoldChange)), , drop = FALSE]
genera <- colnames(bundle$counts)
nodes <- rbind(
  data.frame(id = paste0("genus:", genera), type = "Genus", name = genera, label = genera),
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
