# Fit one configured MaAsLin2 method on the same samples/features as DESeq2.
suppressPackageStartupMessages(library(Maaslin2))
source("workflow/scripts/association_utils.R")
log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")

bundle <- readRDS(snakemake@input$bundle)
marker <- snakemake@params$marker
model <- bundle$models[[marker]]
if (is.null(model)) {
  stop("Marker absent from prepared models: ", marker)
}
features <- colnames(model$counts)
safe_ids <- sprintf("f%d", seq_along(features))
counts <- model$counts
colnames(counts) <- safe_ids
outdir <- snakemake@params$outdir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
set.seed(snakemake@params$seed)
Maaslin2(
  counts,
  model$metadata,
  outdir,
  fixed_effects = c("marker_z", model$covariates),
  min_abundance = 0,
  min_prevalence = 0,
  min_variance = 0,
  analysis_method = snakemake@params$model,
  normalization = snakemake@params$normalization,
  transform = snakemake@params$transform,
  standardize = FALSE,
  plot_heatmap = FALSE,
  plot_scatter = FALSE,
  cores = snakemake@threads
)
transformed <- read.delim(
  file.path(outdir, "features", "filtered_data_norm_transformed.tsv"),
  row.names = 1,
  check.names = FALSE
)
if (any(!is.finite(as.matrix(transformed)))) {
  stop("MaAsLin2 transformation produced nonfinite values; sample equivalence cannot be guaranteed")
}
res <- read.delim(file.path(outdir, "all_results.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
res <- res[res$metadata == "marker_z", , drop = FALSE]
if (!nrow(res) || !any(is.finite(res$pval))) {
  stop("No finite MaAsLin2 marker tests for ", marker)
}
res$feature <- features[match(res$feature, safe_ids)]
if (anyNA(res$feature) || anyDuplicated(res$feature)) {
  stop("Invalid MaAsLin2 feature mapping")
}
if (any(res$N != nrow(counts))) {
  stop("MaAsLin2 changed the prepared sample set for ", marker)
}
stats <- model$feature_stats[match(features, model$feature_stats$feature), ]
out <- data.frame(
  feature = features,
  marker = marker,
  coef = NA_real_,
  stderr = NA_real_,
  pval = NA_real_,
  qval = NA_real_,
  N = nrow(counts),
  N.not.0 = stats$n_nonzero,
  n_samples = nrow(counts),
  n_nonzero = stats$n_nonzero,
  prevalence = stats$prevalence,
  fit_status = "missing_coefficient"
)
index <- match(out$feature, res$feature)
for (column in c("coef", "stderr", "pval", "qval", "N", "N.not.0")) {
  out[[column]] <- res[[column]][index]
}
out$fit_status[!is.na(index)] <- ifelse(is.finite(out$pval[!is.na(index)]), "ok", "nonfinite_pvalue")
out <- association_annotate(out, bundle$annotation)
writeLines(capture.output(sessionInfo()), file.path(outdir, "session_info.txt"))
write.table(out, snakemake@output$tsv, sep = "\t", quote = FALSE, row.names = FALSE)
