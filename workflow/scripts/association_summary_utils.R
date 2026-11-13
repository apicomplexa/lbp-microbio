# BH over the whole planned family; failed tests retain NA and count in the denominator.
association_bh <- function(pvalue) {
  finite <- is.finite(pvalue)
  if (any(pvalue[finite] < 0 | pvalue[finite] > 1)) {
    stop("Invalid p-value")
  }
  qvalue <- rep(NA_real_, length(pvalue))
  qvalue[finite] <- p.adjust(pvalue[finite], method = "BH", n = length(pvalue))
  qvalue
}

association_consensus <- function(deseq2, maaslin2, runs, alpha) {
  key <- function(x) paste(x$marker, x$feature, sep = "\r")
  if (anyDuplicated(key(deseq2))) {
    stop("Duplicate DESeq2 marker/feature tests")
  }
  deseq2$q_global <- association_bh(deseq2$pvalue)
  maaslin2$q_global <- NA_real_
  pairs <- deseq2
  pairs$deseq2_significant <- is.finite(pairs$q_global) & pairs$q_global < alpha
  pairs$n_maaslin2_significant <- 0L
  pairs$n_maaslin2_agree <- 0L
  pairs$n_maaslin2_opposite <- 0L
  agreeing <- vector("list", nrow(pairs))
  for (run in runs) {
    rows <- which(maaslin2$run == run)
    current <- maaslin2[rows, , drop = FALSE]
    if (anyDuplicated(key(current)) || !setequal(key(current), key(deseq2))) {
      stop("MaAsLin2 candidate family differs from DESeq2 for run: ", run)
    }
    current$q_global <- association_bh(current$pval)
    maaslin2$q_global[rows] <- current$q_global
    current <- current[match(key(pairs), key(current)), , drop = FALSE]
    if (any(current$n_samples != pairs$n_samples | current$n_nonzero != pairs$n_nonzero)) {
      stop("Methods used different samples/features for run: ", run)
    }
    significant <- is.finite(current$q_global) & current$q_global < alpha
    same <- is.finite(current$coef) &
      is.finite(pairs$log2FoldChange) &
      sign(current$coef) == sign(pairs$log2FoldChange) &
      current$coef != 0 &
      pairs$log2FoldChange != 0
    agree <- significant & same
    opposite <- significant &
      is.finite(current$coef) &
      is.finite(pairs$log2FoldChange) &
      current$coef * pairs$log2FoldChange < 0
    pairs$n_maaslin2_significant <- pairs$n_maaslin2_significant + significant
    pairs$n_maaslin2_agree <- pairs$n_maaslin2_agree + agree
    pairs$n_maaslin2_opposite <- pairs$n_maaslin2_opposite + opposite
    for (i in which(agree)) {
      agreeing[[i]] <- c(agreeing[[i]], run)
    }
    for (column in c("coef", "stderr", "pval", "qval", "q_global", "fit_status")) {
      pairs[[paste(column, run, sep = "_")]] <- current[[column]]
    }
    pairs[[paste0("significant_", run)]] <- significant
    pairs[[paste0("same_direction_", run)]] <- same
  }
  pairs$agreeing_runs <- vapply(agreeing, paste, collapse = ";", FUN.VALUE = character(1))
  pairs$direction_conflict <- pairs$n_maaslin2_opposite > 0
  pairs$confirmed <- pairs$deseq2_significant & pairs$n_maaslin2_agree > 0
  list(deseq2 = deseq2, maaslin2 = maaslin2, pairs = pairs)
}
