# Prepare one shared sample/feature set per continuous predictor for both methods.
suppressPackageStartupMessages(library(phyloseq))
source("workflow/scripts/association_utils.R")

ps <- readRDS(snakemake@input$ps)
markers <- snakemake@params$markers
covariates <- unlist(snakemake@params$covariates)
categorical <- unlist(snakemake@params$categorical_covariates)
meta <- data.frame(sample_data(ps), check.names = FALSE)
counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  counts <- t(counts)
}
meta <- meta[rownames(counts), , drop = FALSE]
if (!identical(rownames(meta), rownames(counts)) || anyDuplicated(rownames(meta))) {
  stop("Sample metadata/count alignment failed")
}
required <- union(names(markers), covariates)
missing_columns <- setdiff(required, names(meta))
if (length(missing_columns)) {
  stop("Missing metadata columns: ", paste(missing_columns, collapse = ", "))
}
for (variable in setdiff(required, categorical)) {
  meta[[variable]] <- association_numeric(meta[[variable]], variable)
}
for (variable in intersect(required, categorical)) {
  values <- trimws(as.character(meta[[variable]]))
  values[is.na(values) | values == "" | toupper(values) %in% c("NA", "NAN")] <- NA_character_
  meta[[variable]] <- factor(values)
}
# Real count tables must be integers; predicted abundances (PICRUSt2) are non-integer and DESeq2 truncates them.
if (any(!is.finite(counts)) || any(counts < 0)) {
  stop("Association methods require finite, nonnegative abundances")
}
if (isTRUE(snakemake@params$integer_counts) && any(counts != round(counts))) {
  stop("Association methods require integer counts for this dataset")
}
annotation <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
models <- sample_rows <- model_rows <- scale_rows <- list()
labels <- vapply(markers, `[[`, character(1), "label")
for (marker in names(markers)) {
  spec <- markers[[marker]]
  marker_meta <- meta
  if (identical(spec$transform, "LOG")) {
    if (any(meta[[marker]][is.finite(meta[[marker]])] <= 0)) {
      stop("LOG transform requires positive values: ", marker)
    }
    marker_meta[[marker]] <- log(meta[[marker]])
  }
  columns <- union(marker, setdiff(covariates, marker))
  valid <- vapply(
    columns,
    function(variable) {
      value <- marker_meta[[variable]]
      if (is.numeric(value)) is.finite(value) else !is.na(value)
    },
    logical(nrow(meta))
  )
  keep <- rowSums(!valid) == 0
  reasons <- apply(valid, 1, function(ok) paste(columns[!ok], collapse = ";"))
  subset_meta <- marker_meta[keep, , drop = FALSE]
  prepared <- association_design(subset_meta, marker, covariates, categorical)
  subset_counts <- counts[keep, , drop = FALSE]
  subset_counts <- subset_counts[, colSums(subset_counts) > 0, drop = FALSE]
  if (!ncol(subset_counts) || any(rowSums(subset_counts) == 0)) {
    stop("Empty count table/sample for marker: ", marker)
  }
  model_meta <- prepared$metadata[, c("marker_z", prepared$covariates), drop = FALSE]
  stopifnot(identical(rownames(model_meta), rownames(subset_counts)))
  models[[marker]] <- list(
    counts = subset_counts,
    metadata = model_meta,
    covariates = prepared$covariates,
    feature_stats = association_feature_stats(subset_counts)
  )
  sample_rows[[marker]] <- data.frame(
    marker = marker,
    sample = rownames(counts),
    included = keep,
    reason = reasons
  )
  model_rows[[marker]] <- data.frame(
    marker = marker,
    label = labels[[marker]],
    n_samples = nrow(subset_counts),
    n_features = ncol(subset_counts),
    covariates = paste(prepared$covariates, collapse = ";"),
    formula = paste(deparse(reformulate(c(prepared$covariates, "marker_z"))), collapse = " "),
    dropped_covariates = paste(prepared$dropped, collapse = ";")
  )
  scaling <- prepared$scaling
  scaling$transform <- ifelse(scaling$variable == marker, spec$transform, "NONE")
  scale_rows[[marker]] <- cbind(marker = marker, scaling)
}
for (name in c("samples", "models", "scaling")) {
  rows <- switch(name, samples = sample_rows, models = model_rows, scaling = scale_rows)
  write.table(do.call(rbind, rows), snakemake@output[[name]], sep = "\t", quote = FALSE, row.names = FALSE)
}
saveRDS(
  list(
    counts = counts,
    metadata = meta,
    markers = names(markers),
    labels = labels,
    marker_specs = markers,
    models = models,
    annotation = annotation,
    session_info = sessionInfo()
  ),
  snakemake@output$bundle
)
