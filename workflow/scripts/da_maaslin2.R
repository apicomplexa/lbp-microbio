# Differential abundance with one MaAsLin2 run (model x normalization x transform).
suppressMessages(library(phyloseq))
suppressMessages(library(Maaslin2))

source("workflow/scripts/model_utils.R")

ps <- readRDS(snakemake@input$ps)
group_var <- snakemake@params$group_var
reference <- snakemake@params$reference
outdir <- snakemake@params$outdir
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

meta <- data.frame(sample_data(ps), check.names = FALSE)
# Reference first; MaAsLin2 also relevels from `reference`, this just makes it independent of the space in the name
meta[[group_var]] <- stats::relevel(factor(meta[[group_var]]), ref = reference)
covariates <- model_covariates(meta, snakemake@params$covariates)
meta <- meta[, c(group_var, covariates), drop = FALSE]

# MaAsLin2 passes feature names through make.names() ("00010" -> "X00010"), so use safe ids and map back
counts <- as(otu_table(ps), "matrix")
if (taxa_are_rows(ps)) {
  counts <- t(counts)
}
features <- colnames(counts)
safe_ids <- sprintf("f%d", seq_along(features))
colnames(counts) <- safe_ids

set.seed(snakemake@params$seed)
Maaslin2(
  counts,
  meta,
  outdir,
  fixed_effects = c(group_var, covariates),
  reference = paste0(group_var, ",", reference),
  min_prevalence = 0,
  analysis_method = snakemake@params$model,
  normalization = snakemake@params$normalization,
  transform = snakemake@params$transform,
  standardize = FALSE,
  plot_heatmap = FALSE,
  plot_scatter = FALSE,
  cores = snakemake@threads
)

# all_results.tsv holds every feature x term (the returned object lacks the `value` column)
res <- read.delim(file.path(outdir, "all_results.tsv"), check.names = FALSE, colClasses = c(feature = "character"))
res$feature <- features[match(res$feature, safe_ids)]
res$contrast <- ifelse(res$metadata == group_var, contrast_name(res$value, reference), NA_character_)
res <- res[, c("feature", "metadata", "value", "contrast", "coef", "stderr", "pval", "qval", "N", "N.not.0")]

if (!is.null(access(ps, "tax_table"))) {
  annot <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
  res <- cbind(res, annot[match(res$feature, rownames(annot)), , drop = FALSE], row.names = NULL)
}

write.table(res, snakemake@output$tsv, sep = "\t", quote = FALSE, row.names = FALSE)
