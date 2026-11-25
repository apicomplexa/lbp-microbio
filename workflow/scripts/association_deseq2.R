# Wald association with a standardized continuous predictor, adjusted for covariates.
suppressPackageStartupMessages(library(DESeq2))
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
# Non-integer abundances (PICRUSt2 predictions) are truncated to integers, as in the categorical DA (phyloseq_to_deseq2).
count_data <- t(model$counts)
if (any(count_data != round(count_data))) {
  storage.mode(count_data) <- "integer"
}
dds <- DESeqDataSetFromMatrix(
  countData = count_data,
  colData = model$metadata,
  design = reformulate(c(model$covariates, "marker_z"))
)
dds <- estimateSizeFactors(dds, type = "poscounts")
dds <- DESeq(dds, test = "Wald", fitType = "parametric")
if (!"marker_z" %in% resultsNames(dds)) {
  stop("Missing continuous marker coefficient")
}
res <- as.data.frame(results(dds, name = "marker_z", cooksCutoff = FALSE, alpha = snakemake@params$alpha))
stats <- model$feature_stats[match(rownames(res), model$feature_stats$feature), ]
out <- data.frame(
  feature = rownames(res),
  marker = marker,
  res,
  n_samples = nrow(model$counts),
  n_nonzero = stats$n_nonzero,
  prevalence = stats$prevalence,
  fit_status = ifelse(is.finite(res$pvalue), "ok", "nonfinite_pvalue"),
  row.names = NULL
)
out <- association_annotate(out, bundle$annotation)
saveRDS(list(dds = dds, results = res, session_info = sessionInfo()), snakemake@output$rds)
write.table(out, snakemake@output$tsv, sep = "\t", quote = FALSE, row.names = FALSE)
