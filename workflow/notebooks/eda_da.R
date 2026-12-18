#' ---
#' title: "Differential abundance analysis"
#' ---

# %% Params
setwd(rprojroot::find_root("pixi.toml"))
params <- list(
  ps_raw = "data/temp/ps_raw.rds",
  ps_genus = "data/temp/ps/ps_genus.rds"
)
set.seed(8092003)

library(phyloseq)
library(dplyr)
library(microbiome)
library(DESeq2)
library(ggplot2)
library(patchwork)
library(ggpubr)
library(ggrepel)
library(tibble)
library(tidyr)
library(RColorBrewer)
library(Maaslin2)

theme_set(theme_gray(base_family = "DejaVu Sans"))
options(repr.plot.family = "DejaVu Sans")

source("workflow/scripts/plots/plots_pallet.R")

options(
  repr.plot.width = 4,
  repr.plot.height = 4,
  repr.plot.res = 100
)

deseq_pvalue_hist <- function(res) {
  as.data.frame(res) |>
    ggplot(aes(x = pvalue)) +
    geom_histogram(
      binwidth = 0.02,
      boundary = 0
    ) +
    theme_classic()
}

f <- function(var = character(), covar = character()) {
  terms <- c(covar, var)
  if (length(terms) == 0L) {
    return(~1)
  }
  reformulate(terms)
}

# %% Set covariates
covar <- c(
  "d_sex",
  "Host_age",
  "hcd_bmi"
)

# %%
ps_raw <- readRDS(params$ps_raw)
ps_core <- microbiome::core(
  ps_raw,
  detection = 1,
  prevalence = 0.05
)

meta <- data.frame(sample_data(ps_raw))


# %% Hypotheses and analytical tasks

#' # Hypotheses and tasks
#'
#' ::: { .callout-note }
#' ### Primary (biological) hypothesis
#'
#' The magnitude of deviation from the median circulating LBP concentration
#' is associated with differential abundance of individual gut microbial taxa
#' after adjustment for age, sex, and BMI.
#' :::
#'
#' ::: { .callout-note }
#' ### Secondary (mathematical) hypotheses
#'
#' 1. The association includes a quadratic component on the log-abundance
#'    scale in at least 5% of the tested microbial taxa.
#'
#' 2. For taxa exhibiting a U-shaped or inverted U-shaped association,
#'    the extremum is located near the sample median LBP concentration.
#' :::
#'
#' ## Initial analytical plan
#'
#' 1. Define the family of regression models describing the association
#'    between circulating LBP concentration and microbial taxon abundance.
#'
#' 2. Perform differential abundance analysis using the standard DESeq2
#'    negative binomial GLM framework and Wald tests.
#'
#' 3. Apply multiple testing correction and identify significantly
#'    associated microbial taxa.
#'
#' 4. Characterize the direction, magnitude, and functional shape
#'    of the identified associations.

# %% Analytical amendments

#' ## Analytical amendments
#'
#' The initial analytical strategy was revised during exploratory
#' data analysis in response to observed statistical and numerical
#' properties of the ASV count matrix.
#'
#' ### Amendment 01 — Investigation of Wald test behavior
#'
#' **Observation:**
#'
#' The initial DESeq2 analysis revealed an apparently conservative
#' p-value distribution with an excess of near-zero p-values.
#'
#' **Working hypothesis:**
#'
#' The observed distribution may reflect a combination of genuine
#' biological associations, limited statistical power, and numerical
#' difficulties associated with low expected counts.
#'
#' **Additional tasks:**
#'
#' - Investigate the behavior of dispersion and coefficient estimates.
#' - Assess the convergence of the fitted GLMs.
#' - Evaluate the sensitivity of the results to the `minmu` parameter.
#' - Repeat the Wald tests using a lower `minmu`.
#'
#' ### Amendment 02 — Characterization of count matrix sparsity
#'
#' **Objective:**
#'
#' Determine whether the observed statistical behavior may be
#' associated with the sparsity of the ASV count matrix.
#'
#' **Additional tasks:**
#'
#' - Quantify overall count matrix sparsity.
#' - Characterize sample-specific and ASV-specific sparsity.
#' - Investigate ASV prevalence and abundance distributions.
#' - Assess the relationship between ASV prevalence, dispersion,
#'   model convergence, and test statistics.
#' - Evaluate alternative size factor estimation methods.
#'
#' ### Amendment 03 — Evaluation of the Gamma-Poisson framework
#'
#' **Rationale:**
#'
#' Evaluate alternative estimation and testing procedures suitable
#' for count matrices containing a large proportion of low and
#' zero counts.
#'
#' **Additional tasks:**
#'
#' - Evaluate the DESeq2 integration with `glmGamPoi`.
#' - Compare parametric, local, and Gamma-Poisson dispersion fitting.
#' - Assess the frequency of convergence failures and invalid
#'   test statistics.
#' - Compare coefficient estimates and statistical results across
#'   alternative analytical configurations.
#' - Assess the robustness of biological conclusions to the choice
#'   of statistical estimation and testing procedures.
#'
#' ### Amendment 04 — Revision of the hypothesis-testing framework
#'
#' **Rationale:**
#'
#' Replace the initial coefficient-specific Wald testing strategy
#' with nested model comparisons using likelihood-based tests.
#'
#' Evaluate the Gamma-Poisson quasi-likelihood framework as the
#' primary testing procedure, subject to diagnostic assessment
#' and sensitivity analysis.
#'
#' **Additional tasks:**
#'
#' - Perform likelihood-based comparisons of nested models.
#' - Assess statistical calibration and numerical stability.
#' - Evaluate global statistical evidence.
#' - Estimate the prevalence of non-null associations.

# %% Tasks
#' # Tasks
#'
#' 1. Transform circulating LBP concentration into a dimensionless,
#'    median-centered relative deviation:
#'
#'    $$
#'    x_j = \frac{LBP_j}{LBP_{\mathrm{median}}} - 1
#'    $$
#'    $$
#'    x_{sq} = x^2
#'    $$
#'
#' 2. Define a family of regression models:
#'
#'    1. `M0` **Null model**: `~ Covar`
#'       - No association with LBP.
#'
#'    2. `ML` **Linear model**: `~ Covar + x`
#'       - Directional linear association.
#'
#'    3. `MUc` **Median-centered quadratic model**: `~ Covar + x_sq`
#'       - Symmetric quadratic association with the extremum fixed at zero.
#'
#'    4. `MU` **Unconstrained quadratic model**: `~ Covar + x + x_sq`
#'       - Quadratic association with a freely estimated extremum.
#'
#' 3. Perform hypothesis testing using nested model comparisons:
#'
#'    1. `Tprim` - `M0 vs MUc` — test the primary biological hypothesis:
#'       association between the magnitude of LBP deviation and
#'       differential taxon abundance.
#'
#'    2. `Tlin` - `M0 vs ML` — test for a directional linear association
#'       between LBP concentration and taxon abundance.
#'
#'    3. `Tquad` - `ML vs MU` — test whether the inclusion of a quadratic term
#'       significantly improves model fit.
#'
#'       Estimate a lower confidence bound on the proportion of taxa
#'       with a non-zero quadratic component using partial conjunction
#'       testing.
#'
#'    4. `Tcent` - `MUc vs MU` — test whether allowing a non-zero slope at the
#'       median LBP concentration significantly improves model fit.
#'
#'    5. `Tfull` - `M0 vs MU`
#'
#' 4. Characterize the geometry of quadratic associations:
#'
#'    1. Determine the direction of curvature.
#'    2. Estimate the location of the extremum:
#'
#'       $$
#'       x_i^* = -\frac{\beta_{1i}}{2\beta_{2i}}
#'       $$
#'
#'    3. Distinguish U-shaped, inverted U-shaped, and monotonic
#'       associations within the observed LBP range.
#'    4. Assess the proximity of the estimated extremum to the median
#'       LBP concentration, accounting for estimation uncertainty.
#'
#' 5. Address the high sparsity of the ASV count matrix
#'
#' 6. Account for multiple hypothesis testing and assess the
#'    robustness of the results:
#'
#'    1. Assess global statistical evidence and effect prevalence.
#'    2. Perform sensitivity analysis for influential observations.
#'    3. Report effect sizes and uncertainty estimates.

# %% SETUP HYPOTHESIS
#' # Transform data (Task 1)

lpb_median <- median(sample_data(ps_core)$lpb, na.rm = TRUE)
sample_data(ps_core)$lpb_c <- sample_data(ps_core)$lpb / lpb_median - 1
sample_data(ps_core)$lpb_c2 <- sample_data(ps_core)$lpb_c^2

# ps_core_no_lpb_out <- subset_samples(ps_core, lpb_c < 0.5)

df <- data.frame(sample_data(ps_core))


p1 <- ggplot(df, aes(lpb)) + geom_density()
p2 <- ggplot(df, aes(lpb_c)) + geom_density()
p3 <- ggplot(df, aes(lpb_c2)) + geom_density()

options(repr.plot.width = 8, repr.plot.height = 2)
(p1 | p2 | p3)

# %% Establish regression models (Task 2)

dsc <- phyloseq_to_deseq2(ps_core, f(covar = covar))
dsc <- estimateSizeFactors(dsc, type = "poscounts")

setup_model <- function(var, covar, dsc) {
  m <- f(var, covar)
  design(dsc) <- m
  list(
    model = m,
    dsc = dsc
  )
}

models <- lapply(
  list(M0 = character(), ML = "lpb_c", MUc = "lpb_c2", MU = c("lpb_c", "lpb_c2")),
  setup_model,
  covar = covar,
  dsc = dsc
)

# %% TEST MODELS
# -------------------

# %% Test ML with default Deseq2 and Wald-test
#' # Test ML (linear directed association) with DEseq2 - Wald test
dds_ML_wald <- DESeq(
  models$ML$dsc,
  test = "Wald",
  fitType = "parametric"
)

# %%
res_ML_wald <- results(dds_ML_wald, alpha = 0.05)
options(repr.plot.width = 4, repr.plot.height = 4)
plotDispEsts(dds_ML_wald)
deseq_pvalue_hist(res_ML_wald)
#' P-value hist plot looks conservative in general
#' buuuuuuut this beautiful near-zero peak
#' May be it's meaningful signal covered with trash signal of sparse samples
#' May be run with lower minmu

# %%  Test ML - linear hypothesis with Deseq2, Wald-test and minmu 1e-6
dds_ML_wald_mu <- DESeq(
  models$ML$dsc,
  test = "Wald",
  fitType = "parametric",
  sfType = "poscounts",
  minmu = 1e-6,
)

# %%
res_ML_wald_mu <- results(dds_ML_wald_mu, alpha = 0.05)
plotDispEsts(dds_ML_wald_mu)
deseq_pvalue_hist(res_ML_wald_mu)
#' Firstly increasing of near zero peak compare with previous result
#' may be proof of real signal.

# %% zero-counts ASVs per sample
#' To test hypothesis about rarefied data
#' I'll plot distribution of zero-counts ASVs per sample
#' and calculate OTU matrix Sparsity

zero_asv_per_sample <- (data.frame(otu_table(ps_core)) == 0) |>
  colSums() |>
  data.frame()

colnames(zero_asv_per_sample) <- c("zero_ASVs")
zero_asv_per_sample <- zero_asv_per_sample / ntaxa(ps_core)
summary(zero_asv_per_sample)
ggplot(zero_asv_per_sample, aes(zero_ASVs)) +
  geom_histogram()

sparsity <- sum((matrix(otu_table(ps_core)) == 0)) / length(matrix(otu_table(ps_core)))
paste("OTU matrix Sparsity:", sparsity)
#' As I predicted at least 40% in-sample ASVs have no count in that sample
#' So may be try to use DESeq2 fit function 'glmGamPoi' created for
#' high sparse scRNA data

# %%   Test ML - linear hypothesis with LRT - glmGamPoi
dds_ML_M0_glm <- DESeq(
  models$ML$dsc,
  test = "LRT",
  reduced = models$M0$model,
  fitType = "glmGamPoi",
  minReplicatesForReplace = Inf
)
# %%
res_ML_M0_glm <- results(dds_ML_M0_glm, alpha = 0.05)
plotDispEsts(dds_ML_M0_glm)
deseq_pvalue_hist(res_ML_M0_glm)
#' So so so looks tasty there is strong signal
#' But I also wants to test parabolic model
#' May be it will fit data better
#' And I have to prove independency this results from glmGamPoi

# %% Prove glmGamPoi results independency

dds_ML_lrt <- list(
  default = DESeq(
    models$ML$dsc,
    test = "LRT",
    reduced = models$M0$model,
    fitType = "parametric",
    sfType = "poscounts",
    minReplicatesForReplace = Inf
  ),
  low_mu = DESeq(
    models$ML$dsc,
    test = "LRT",
    reduced = models$M0$model,
    fitType = "local",
    sfType = "poscounts",
    minmu = 1e-6,
    minReplicatesForReplace = Inf
  ),
  gp = DESeq(
    models$ML$dsc,
    test = "LRT",
    reduced = models$M0$model,
    fitType = "glmGamPoi",
    sfType = "poscounts",
    minReplicatesForReplace = Inf
  )
)


# %% Test is results are explained by DESeq method switch (to glmGamPoi)
#' Test is different results above
#' (weak signal on p-values-hists for classic DESeq ant strong for glmGamPoi)
#' are results more about method then data
#' Plot p-values from parametric to p-values from glmGamPoi
#' to analyze if fitting method define results

p_wald_lowmu_2_p_gp <- data.frame(
  lowmu = res_ML_wald_mu$pvalue,
  gp = results(dds_ML_lrt$gp)$pvalue
)
wald_gp <- ggplot(p_wald_lowmu_2_p_gp, aes(x = lowmu, y = gp)) +
  geom_point() +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  labs(title = "Wald Low Mu vs LRT GLP")

p_lowmu_2_p_gp <- data.frame(
  lowmu = results(dds_ML_lrt$low_mu)$pvalue,
  gp = results(dds_ML_lrt$gp)$pvalue
)
lrt_mu_gp <- ggplot(p_lowmu_2_p_gp, aes(x = lowmu, y = gp)) +
  geom_point() +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  labs(title = "LTR Low Mu vs LRT GLP")

low_mu_wald_lrt <- ggplot(
  data.frame(
    lrt = results(dds_ML_lrt$low_mu)$pvalue,
    wald = res_ML_wald_mu$pvalue
  ),
  aes(x = lrt, y = wald)
) +
  geom_point() +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed"
  ) +
  labs(title = "Wald Low Mu vs LRT Low Mu")

options(repr.plot.width = 12, repr.plot.height = 4)
wald_gp | lrt_mu_gp | low_mu_wald_lrt

#' Ok... We have diagonal association and vertical line
#' which means:
#' 1. In general microbiome DA doesn't sensitive for fitting function
#'    that's very good point to, firstly, accept glmGamPoi as valid choice,
#'    secondly, glmGamPoi results is acceptable as biological signal
#'    but it needed to test with general p-value (see below)
#' 2. Lost of ASVs DA valued as insignificant standard DESeq procedure
#'    in glmGamPoi design gets p-values distributed form 0 to 1.0.
#'    That's good point proving my hypothesis about insufficiency of standard
#'    DESeq algorithm to calculable DA for high sparse matrix.
# %%
sapply(
  dds_ML_lrt,
  function(dds) {
    stat <- mcols(dds)$LRTStatistic
    p <- mcols(dds)$LRTPvalue

    c(
      negative_stat = sum(stat < -1e-6, na.rm = TRUE),
      min_stat = min(stat, na.rm = TRUE),
      exact_one = sum(p == 1, na.rm = TRUE),
      exact_zero = sum(p == 0, na.rm = TRUE)
    )
  }
)
#' So negative statistics in standard DESeq LRT are mathematically impossible
#' That's exact prove about my assumption about DESeq2 internal error
#' with processing high-spare counts matrix
#'
#' ::: { .callout-note }
#' So these evidences (p-values scaters and tab of negative LTR statistics) proves
#' insolvency of classic DESeq2 model and choice Gamma-Poisson Generalized Linear Models
#' as fitting function
#' :::

# %% TEST HYPOTHESIS WITH LRT - GLP
#' Perform hypothesis testing with DESeq2 LRT and GLP

# %% Set test pairs

comparisons <- list(
  Tprim = c("M0", "MUc"),
  Tlin = c("M0", "ML"),
  Tquad = c("ML", "MU"),
  Tcent = c("MUc", "MU"),
  Tfull = c("M0", "MU")
)


# %% Perform comparisons

ddss <- lapply(comparisons, function(comp) {
  dds <- DESeq(
    models[[comp[2]]]$dsc,
    test = "LRT",
    reduced = models[[comp[1]]]$model,
    fitType = "glmGamPoi",
    sfType = "poscounts",
    minReplicatesForReplace = Inf
  )
  res <- results(dds, alpha = 0.05)
  invisible(list(
    dds = dds,
    res = res
  ))
})

# %%
ddss_plots <- Map(
  function(d, name) {
    list(
      wrap_elements(full = ~ plotDispEsts(d$dds)) +
        ggtitle(paste0(
          name,
          " (",
          paste(comparisons[[name]], collapse = " vs. "),
          ")"
        )),
      deseq_pvalue_hist(d$res)
    )
  },
  ddss,
  names(ddss)
)
options(repr.plot.width = 16, repr.plot.height = 8)
wrap_plots(
  unlist(ddss_plots, recursive = FALSE),
  ncol = length(ddss),
  nrow = 2,
  byrow = FALSE,
  heights = c(1, 1)
)
# %%

do.call(
  rbind,
  lapply(ddss, function(d) {
    p <- d$res$pvalue
    data.frame(
      n_tested = sum(!is.na(p)),
      n_p05 = sum(p < 0.05, na.rm = TRUE),
      n_p01 = sum(p < 0.01, na.rm = TRUE),
      n_fdr05 = sum(d$res$padj < 0.05, na.rm = TRUE),
      n_fdr01 = sum(d$res$padj < 0.01, na.rm = TRUE),
      median_p = median(p, na.rm = TRUE),
      enrichment_05 = mean(p < 0.05, na.rm = TRUE) / 0.05
    )
  })
)

# %% Find extremum of parabola

dds_sq <- ddss$Tfull$dds

res_b1 <- results(dds_sq, name = "lpb_c")
res_b2 <- results(dds_sq, name = "lpb_c2")


res_full <- data.frame(
  baseMean = res_b1$baseMean,
  b1 = res_b1$log2FoldChange,
  b2 = res_b2$log2FoldChange,
  se_b1 = res_b1$lfcSE,
  se_b2 = res_b2$lfcSE,
  stat = res_b1$stat,
  pvalue = res_b1$pvalue,
  padj = res_b1$padj,
  row.names = rownames(res_b1)
)


# %%
library(dplyr)
library(tidyr)
library(ggplot2)

x_seq <- seq(
  from = min(sample_data(ps_core)$lpb_c, na.rm = TRUE),
  to = max(sample_data(ps_core)$lpb_c, na.rm = TRUE),
  length.out = 200
)

curve_df <- res_full %>%
  tibble::rownames_to_column("ASV") %>%
  select(ASV, b1, b2, padj) %>%
  tidyr::crossing(x = x_seq) %>%
  mutate(
    y = b1 * x + b2 * x^2
  )

sig_asv <- res_full %>%
  tibble::rownames_to_column("ASV") %>%
  filter(padj < 0.05) %>%
  pull(ASV)

curve_df_sig <- curve_df %>%
  filter(ASV %in% sig_asv)

ggplot(curve_df_sig, aes(x = x, y = y, group = ASV)) +
  geom_line(alpha = 0.5) +
  theme_bw() +
  labs(
    x = "Centered LBP",
    y = expression(beta[1] * x + beta[2] * x^2),
    title = "Quadratic trends across ASVs"
  ) +
  coord_cartesian(ylim = c(-5, 5)) +
  geom_rug(
    data = data.frame(sample_data(ps_core)),
    aes(x = lpb_c),
    inherit.aes = FALSE,
    alpha = 0.2
  )

# %%
summary(res_full[, c("b1", "b2", "se_b1", "se_b2")])

# %%
lbp_limits <- quantile(
  sample_data(ps_core)$lpb_c,
  probs = c(0.025, 0.975),
  na.rm = TRUE
)

res_shape <- res_full |>
  mutate(
    vertex = -b1 / (2 * b2),
    shape = case_when(
      b2 > 0 ~ "U-shaped",
      b2 < 0 ~ "Inverted U-shaped",
      b2 == 0 ~ "Linear"
    ),
    vertex_in_core = between(
      vertex,
      .env$lbp_limits[[1]],
      .env$lbp_limits[[2]]
    )
  )

# %%
options(repr.plot.width = 8, repr.plot.height = 3)
ggplot(
  filter(res_shape, padj < 0.05, vertex_in_core),
  aes(x = vertex, fill = shape)
) +
  geom_density(alpha = 0.3) +
  geom_rug(
    data = data.frame(sample_data(ps_core)),
    aes(x = lpb_c),
    inherit.aes = FALSE,
    alpha = 0.2
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_bw() +
  labs(
    x = "Estimated turning point of centered LBP",
    y = "Density",
    fill = "Curve shape"
  )

res_shape |>
  filter(padj < 0.05, vertex_in_core) |>
  ggplot(aes(x = vertex, color = shape)) +
  stat_ecdf(linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_bw() +
  labs(
    x = "Estimated turning point of centered LBP",
    y = "Cumulative proportion",
    color = "Curve shape"
  )

# %%
res_shape |>
  filter(padj < 0.05, vertex_in_core) |>
  group_by(shape) |>
  summarise(
    n = n(),
    median_b1 = median(b1),
    median_b2 = median(b2),
    median_vertex = median(vertex),
    pct_negative_b1 = mean(b1 < 0) * 100,
    .groups = "drop"
  )
