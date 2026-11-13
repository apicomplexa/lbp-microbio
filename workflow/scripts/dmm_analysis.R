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
tests <- list()
models <- list()
for (k in c(2L, 3L)) {
  group <- if (k == 2L) "lbp_normal" else "lbp_tertile"
  cluster <- factor(mixture(fits[[k]], assign = TRUE))
  stopifnot(identical(names(cluster), rownames(meta)))
  assignments[[paste0("dmm_k", k)]] <- cluster
  dat <- data.frame(cluster = cluster, meta, check.names = FALSE)
  stopifnot(!anyNA(dat[, c("cluster", group, "d_sex")]))
  tab <- table(dat[[group]], dat$cluster)
  chi <- chisq.test(tab, simulate.p.value = TRUE, B = snakemake@params$chi_replicates)
  fisher <- fisher.test(tab)
  model <- nnet::multinom(reformulate(c(group, "d_sex"), response = "cluster"), data = dat, trace = FALSE)
  if (model$convergence != 0) {
    stop("Multinomial regression did not converge for k = ", k)
  }
  lr <- car::Anova(model, type = "III")
  tests[[as.character(k)]] <- data.frame(
    k = k,
    group = group,
    test = c("Chi-squared (Monte Carlo)", "Fisher exact", "Multinomial LR (sex-adjusted)"),
    statistic = c(unname(chi$statistic), NA, lr[group, "LR Chisq"]),
    df = c(NA, NA, lr[group, "Df"]),
    pvalue = c(chi$p.value, fisher$p.value, lr[group, "Pr(>Chisq)"])
  )
  models[[as.character(k)]] <- model
}
tests <- do.call(rbind, tests)
result <- list(ps = ps, fits = fits, scores = scores, assignments = assignments, tests = tests, models = models)
for (path in snakemake@output) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
}
saveRDS(result, snakemake@output$rds)
saveRDS(ps, snakemake@output$ps)
for (name in c("scores", "assignments", "tests")) {
  write.table(result[[name]], snakemake@output[[name]], sep = "\t", quote = FALSE, row.names = FALSE)
}
