source("workflow/scripts/model_utils.R")

#' Samples flagged as outliers in a PCoA by Mahalanobis distance on the ordination scores.
#'
#' @param pcoa ordination with a `points` matrix of scores, e.g. `plot_pcoa()$pcoa` (`vegan::wcmdscale()`).
#' @param level chi-square quantile (2 df) above which a sample counts as an outlier.
#' @return character vector of sample names, empty when there are no outliers.
pcoa_outliers <- function(pcoa, level = 0.975) {
  scores <- as.data.frame(pcoa$points)
  d2 <- stats::mahalanobis(scores, colMeans(scores), stats::cov(scores))
  names(which(d2 > stats::qchisq(level, df = 2)))
}

#' Test homogeneity of group dispersions with `vegan::betadisper` and its marginal ANOVA.
#'
#' @param dist a `dist` object.
#' @param group factor (or vector) of group labels in the order of `labels(dist)`.
#' @return list(betadisper, group_distances = tidy data.frame, anova = data.frame).
betadisper_test <- function(dist, group) {
  bd <- vegan::betadisper(dist, group)
  group_distances <- data.frame(
    group = names(bd$group.distances),
    mean_distance = unname(bd$group.distances)
  )
  list(
    betadisper = bd,
    group_distances = group_distances,
    anova = data.frame(stats::anova(bd, by = "margin"), check.names = FALSE)
  )
}

#' PERMANOVA (`vegan::adonis2`, marginal effects) of a group variable adjusted for covariates.
#'
#' @param dist a `dist` object.
#' @param meta data.frame of sample metadata; rows must match `labels(dist)` (they are reordered if needed).
#' @param group_var name of the column in `meta` holding the group variable.
#' @param covariates covariate columns; single-level ones are dropped by `model_covariates()`.
#' @param permutations number of permutations.
#' @param seed seed set right before the test.
#' @return the adonis2 table as data.frame.
permanova <- function(dist, meta, group_var, covariates = c("d_sex", "batch"), permutations = 9999, seed) {
  samples <- labels(dist)
  if (is.null(rownames(meta)) || !setequal(rownames(meta), samples) || anyDuplicated(rownames(meta))) {
    stop("rownames(meta) do not match the samples of dist")
  }
  meta <- meta[samples, , drop = FALSE]

  rhs <- paste(c(group_var, model_covariates(meta, covariates)), collapse = " + ")
  # the formula is evaluated by adonis2 in its own environment, so it has to carry `dist` with it
  env <- new.env(parent = globalenv())
  env$dist <- dist
  f <- stats::as.formula(paste("dist ~", rhs), env = env)

  set.seed(seed)
  res <- vegan::adonis2(f, meta, by = "margin", permutations = permute::how(nperm = permutations))
  data.frame(res, check.names = FALSE)
}

#' Rarefy to even depth and compute Bray-Curtis distances.
#'
#' @param ps phyloseq object.
#' @param seed seed for the rarefaction.
#' @return list(ps = rarefied phyloseq, dist = Bray-Curtis `dist`).
rarefied_bray <- function(ps, seed) {
  ps_rare <- phyloseq::rarefy_even_depth(ps, rngseed = seed)
  list(ps = ps_rare, dist = phyloseq::distance(ps_rare, method = "bray"))
}
