#' Keep only the covariates that vary across samples.
#'
#' A factor with a single level (e.g. `batch` while all samples sit in one batch) makes the design
#' matrix rank-deficient in DESeq2, MaAsLin2 and PERMANOVA, so such covariates are dropped with a message.
#'
#' @param meta data.frame of sample metadata.
#' @param covariates character vector of column names in `meta`.
#' @return the subset of `covariates` with more than one distinct non-NA value.
model_covariates <- function(meta, covariates) {
  varies <- vapply(covariates, \(v) length(unique(stats::na.omit(meta[[v]]))) > 1, logical(1))
  if (any(!varies)) {
    message("Dropping constant covariate(s): ", paste(covariates[!varies], collapse = ", "))
  }
  covariates[varies]
}

#' Name of a two-group contrast, shared by DESeq2 and MaAsLin2 result tables.
contrast_name <- function(level, reference) {
  paste(level, "vs", reference)
}
