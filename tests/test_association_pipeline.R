# Controlled end-to-end preparation and coefficient tests; no workflow or project outputs.
suppressPackageStartupMessages(library(phyloseq))
setClass(
  "AssociationTestSnakemake",
  slots = c(input = "list", output = "list", params = "list", threads = "numeric", log = "list")
)
temporary <- tempfile("association-test-")
dir.create(temporary)
run_rule <- function(script, input, output, params) {
  snakemake <- new(
    "AssociationTestSnakemake",
    input = input,
    output = output,
    params = params,
    threads = 1,
    log = list(file.path(temporary, paste0(basename(script), ".log")))
  )
  output_sinks <- sink.number()
  on.exit({
    if (sink.number(type = "message") != 2) {
      sink(type = "message")
    }
    while (sink.number() > output_sinks) {
      sink()
    }
  })
  source(script, local = TRUE)
}

set.seed(8103)
n <- 64
p <- 80
metadata <- data.frame(
  marker = rnorm(n),
  hcd_bmi = rnorm(n, 25, 3),
  age = runif(n, 30, 70),
  sex = rep(c("female", "male"), n / 2),
  batch = "B1",
  row.names = paste0("s", seq_len(n))
)
counts <- matrix(
  rnbinom(n * p, mu = 100, size = 10),
  nrow = n,
  dimnames = list(rownames(metadata), paste0("g-", seq_len(p)))
)
counts[, 1] <- rnbinom(n, mu = exp(5 + 1.5 * metadata$marker), size = 15)
counts[, p] <- 0
counts[1, p] <- 100
metadata$marker[1] <- NA
metadata$age[2] <- Inf
taxonomy <- matrix(colnames(counts), ncol = 1, dimnames = list(colnames(counts), "genus"))
ps <- phyloseq(otu_table(counts, taxa_are_rows = FALSE), sample_data(metadata), tax_table(taxonomy))
ps_path <- file.path(temporary, "ps.rds")
saveRDS(ps, ps_path)
prepared <- setNames(
  as.list(file.path(temporary, c("bundle.rds", "samples.tsv", "models.tsv", "scaling.tsv"))),
  c("bundle", "samples", "models", "scaling")
)
params <- list(
  markers = list(
    marker = list(label = "Marker", transform = "NONE"),
    hcd_bmi = list(label = "BMI", transform = "NONE")
  ),
  covariates = c("sex", "age", "hcd_bmi", "batch"),
  categorical_covariates = c("sex", "batch")
)
run_rule("workflow/scripts/prepare_associations.R", list(ps = ps_path), prepared, params)
bundle <- readRDS(prepared$bundle)
model <- bundle$models$marker
stopifnot(
  nrow(model$counts) == n - 2,
  ncol(model$counts) == p - 1,
  identical(rownames(model$counts), rownames(model$metadata)),
  !"hcd_bmi" %in% bundle$models$hcd_bmi$covariates,
  nrow(bundle$models$hcd_bmi$counts) == n - 1,
  abs(sd(model$metadata$marker_z) - 1) < 1e-10
)
samples <- read.delim(prepared$samples)
stopifnot(samples$reason[samples$marker == "marker" & samples$sample == "s1"] == "marker")
stopifnot(samples$reason[samples$marker == "marker" & samples$sample == "s2"] == "age")

ds_output <- list(rds = file.path(temporary, "ds.rds"), tsv = file.path(temporary, "ds.tsv"))
run_rule(
  "workflow/scripts/association_deseq2.R",
  list(bundle = prepared$bundle),
  ds_output,
  list(marker = "marker", alpha = 0.05)
)
ma_output <- list(tsv = file.path(temporary, "ma.tsv"))
run_rule(
  "workflow/scripts/association_maaslin2.R",
  list(bundle = prepared$bundle),
  ma_output,
  list(
    marker = "marker",
    model = "LM",
    normalization = "TSS",
    transform = "LOG",
    seed = 8103,
    outdir = file.path(temporary, "maaslin2")
  )
)
ds <- read.delim(ds_output$tsv)
ma <- read.delim(ma_output$tsv)
stopifnot(
  setequal(ds$feature, ma$feature),
  all(ds$n_samples == n - 2),
  all(ma$n_samples == n - 2),
  ds$log2FoldChange[ds$feature == "g-1"] > 0,
  ds$pvalue[ds$feature == "g-1"] < 0.001,
  ma$coef[ma$feature == "g-1"] > 0,
  ma$pval[ma$feature == "g-1"] < 0.001
)
cat("Preparation, sample alignment, self-BMI exclusion, DESeq2 and MaAsLin2 coefficient tests passed.\n")
