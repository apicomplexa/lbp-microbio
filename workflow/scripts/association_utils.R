association_numeric <- function(x, variable) {
  if (is.numeric(x)) {
    return(as.numeric(x))
  }

  value <- trimws(as.character(x))
  missing <- is.na(value) | value == "" | toupper(value) %in% c("NA", "NAN")
  parsed <- suppressWarnings(as.numeric(value))
  invalid <- !missing & is.na(parsed)
  if (any(invalid)) {
    examples <- paste(utils::head(unique(value[invalid]), 3), collapse = ", ")
    stop("Invalid or censored numeric value(s) in ", variable, ": ", examples)
  }
  parsed[missing] <- NA_real_
  parsed
}

association_scale <- function(x, variable) {
  center <- mean(x)
  scale <- stats::sd(x)
  if (!is.finite(scale) || scale <= 0) {
    stop("Cannot standardize constant variable: ", variable)
  }
  list(value = (x - center) / scale, center = center, scale = scale)
}

association_design <- function(meta, marker, covariates, categorical) {
  dropped <- character()
  effective <- covariates
  if (marker %in% effective) {
    effective <- setdiff(effective, marker)
    dropped <- c(dropped, paste0(marker, " (self covariate removed)"))
  }

  scale_rows <- list()
  marker_scaled <- association_scale(meta[[marker]], marker)
  meta$marker_z <- marker_scaled$value
  scale_rows[[length(scale_rows) + 1L]] <- data.frame(
    variable = marker,
    transform = "z-score",
    center = marker_scaled$center,
    scale = marker_scaled$scale
  )

  for (variable in effective) {
    if (length(unique(meta[[variable]])) < 2) {
      dropped <- c(dropped, paste0(variable, " (constant after complete-case filtering)"))
      next
    }
    if (variable %in% categorical) {
      meta[[variable]] <- droplevels(factor(meta[[variable]]))
    } else {
      scaled <- association_scale(meta[[variable]], variable)
      meta[[variable]] <- scaled$value
      scale_rows[[length(scale_rows) + 1L]] <- data.frame(
        variable = variable,
        transform = "z-score",
        center = scaled$center,
        scale = scaled$scale
      )
    }
  }
  effective <- setdiff(effective, sub(" \\(.*$", "", dropped))

  design <- stats::reformulate(c("marker_z", effective))
  matrix <- stats::model.matrix(design, meta)
  if (nrow(matrix) <= ncol(matrix)) {
    stop("Insufficient samples for model: n=", nrow(matrix), ", parameters=", ncol(matrix))
  }
  if (qr(matrix)$rank < ncol(matrix)) {
    stop("Rank-deficient association design for marker: ", marker)
  }

  list(
    metadata = meta,
    covariates = effective,
    dropped = dropped,
    scaling = do.call(rbind, scale_rows)
  )
}

association_feature_stats <- function(counts) {
  data.frame(
    feature = colnames(counts),
    n_nonzero = colSums(counts > 0),
    prevalence = colMeans(counts > 0),
    row.names = NULL
  )
}

association_read_bundle <- function(path) readRDS(path)

association_annotate <- function(x, annotation) {
  cbind(x, annotation[match(x$feature, rownames(annotation)), , drop = FALSE], row.names = NULL)
}
