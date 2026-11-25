suppressPackageStartupMessages({
  library(phyloseq)
  library(DirichletMultinomial)
})

set.seed(as.integer(snakemake@params$seed))
ps <- microbiome::core(
  readRDS(snakemake@input$ps),
  detection = snakemake@params$detection,
  prevalence = snakemake@params$prevalence
)
counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  counts <- t(counts)
}
stopifnot(all(rowSums(counts) > 0), all(counts >= 0), all(counts == round(counts)))
meta <- data.frame(sample_data(ps))[rownames(counts), , drop = FALSE]
fits <- lapply(seq_len(snakemake@params$max_components), dmn, count = counts, verbose = FALSE)
scores <- data.frame(
  k = seq_along(fits),
  Laplace = vapply(fits, laplace, numeric(1)),
  BIC = vapply(fits, BIC, numeric(1)),
  AIC = vapply(fits, AIC, numeric(1))
)
stopifnot(all(is.finite(scores$Laplace)))
assignments <- data.frame(sample_id = rownames(meta), meta, check.names = FALSE)
for (k in seq_along(fits)[-1]) {
  cluster <- factor(mixture(fits[[k]], assign = TRUE))
  stopifnot(identical(names(cluster), rownames(meta)))
  assignments[[paste0("dmm_k", k)]] <- cluster
}
result <- list(ps = ps, fits = fits, scores = scores, assignments = assignments)
for (path in snakemake@output) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
}
saveRDS(result, snakemake@output$rds)
saveRDS(ps, snakemake@output$ps)
for (name in c("scores", "assignments")) {
  write.table(result[[name]], snakemake@output[[name]], sep = "\t", quote = FALSE, row.names = FALSE)
}
