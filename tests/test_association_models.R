source("workflow/scripts/association_utils.R")

# Standardization preserves a centered unit-SD predictor.
z <- association_scale(c(1, 2, 3, 4), "x")
stopifnot(abs(mean(z$value)) < 1e-12, abs(stats::sd(z$value) - 1) < 1e-12)

# Self-adjustment is excluded and continuous covariates are scaled.
meta <- data.frame(
  marker = 1:8,
  hcd_bmi = c(20, 22, 21, 24, 23, 27, 26, 28),
  age = c(30, 31, 35, 32, 37, 33, 34, 38),
  sex = factor(rep(c("f", "m"), 4)),
  batch = factor(rep("b1", 8))
)
d <- association_design(meta, "hcd_bmi", c("hcd_bmi", "age", "sex", "batch"), c("sex", "batch"))
stopifnot(
  identical(d$covariates, c("age", "sex")),
  !"hcd_bmi" %in% d$covariates,
  "hcd_bmi (self covariate removed)" %in% d$dropped,
  "batch (constant after complete-case filtering)" %in% d$dropped,
  abs(mean(d$metadata$age)) < 1e-12,
  abs(stats::sd(d$metadata$age) - 1) < 1e-12,
  all(c("hcd_bmi", "age") %in% d$scaling$variable)
)

# Rank deficiency must fail loudly rather than silently removing a covariate.
collinear <- transform(meta, age2 = age * 2)
err <- try(association_design(collinear, "marker", c("age", "age2"), character()), silent = TRUE)
stopifnot(inherits(err, "try-error"), grepl("Rank-deficient", as.character(err)))

# Metadata/count row-order mismatches are caught by the preparation contract.
counts <- matrix(1:8, nrow = 4, dimnames = list(c("s1", "s2", "s3", "s4"), c("g1", "g2")))
stopifnot(all(association_feature_stats(counts)$n_nonzero == c(4, 4)))

# Numeric columns accept common missing tokens and infinities (excluded later),
# while assay censoring and malformed values fail explicitly.
parsed <- association_numeric(c("1.5", "", "NA", "NaN", "Inf", "-Inf"), "marker")
stopifnot(identical(parsed[1], 1.5), all(is.na(parsed[2:4])), identical(parsed[5:6], c(Inf, -Inf)))
err <- try(association_numeric(c("1", "<0.034"), "assay"), silent = TRUE)
stopifnot(inherits(err, "try-error"), grepl("Invalid or censored", as.character(err)))
