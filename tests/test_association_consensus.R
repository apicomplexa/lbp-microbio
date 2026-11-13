source("workflow/scripts/association_summary_utils.R")

# The global family includes both markers and failed tests in its denominator.
stopifnot(isTRUE(all.equal(association_bh(c(0.01, 0.04, NA_real_)), c(0.03, 0.06, NA_real_))))
ds <- data.frame(
  marker = c("m1", "m1", "m2", "m2"),
  feature = c("g1", "g2", "g1", "g2"),
  pvalue = c(0.001, 0.001, 0.9, NA_real_),
  log2FoldChange = c(1, -1, 1, 1),
  n_samples = 20,
  n_nonzero = 15
)
ma <- rbind(
  data.frame(
    run = "a",
    ds[, c("marker", "feature", "n_samples", "n_nonzero")],
    coef = c(1, 1, 1, 1),
    stderr = 0.1,
    pval = c(0.001, 0.001, 0.9, 0.001),
    qval = 0.001,
    fit_status = "ok"
  ),
  data.frame(
    run = "b",
    ds[, c("marker", "feature", "n_samples", "n_nonzero")],
    coef = c(-1, 1, 1, 1),
    stderr = 0.1,
    pval = c(0.001, 0.001, 0.9, 0.001),
    qval = 0.001,
    fit_status = "ok"
  )
)
# Input order is deliberately different between methods.
ma <- ma[c(4, 2, 1, 3, 8, 6, 5, 7), ]
result <- association_consensus(ds, ma, c("a", "b"), 0.05)
stopifnot(
  identical(result$pairs$confirmed, c(TRUE, FALSE, FALSE, FALSE)),
  result$pairs$agreeing_runs[1] == "a",
  result$pairs$direction_conflict[1],
  result$pairs$n_maaslin2_opposite[2] == 2,
  all(result$maaslin2$q_global[result$maaslin2$pval == 0.001] < 0.05)
)
bad <- ma
bad$n_samples[1] <- 19
stopifnot(inherits(try(association_consensus(ds, bad, c("a", "b"), 0.05), silent = TRUE), "try-error"))
stopifnot(inherits(try(association_consensus(ds, ma[-1, ], c("a", "b"), 0.05), silent = TRUE), "try-error"))
