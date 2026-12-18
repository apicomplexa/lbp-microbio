# Differential abundance with DESeq2: LRT of every non-reference group level against the reference.
suppressMessages(library(phyloseq))
suppressMessages(library(DESeq2))

source("workflow/scripts/model_utils.R")

ps <- readRDS(snakemake@input$ps)
group_var <- snakemake@params$group_var
reference <- snakemake@params$reference

# Treatment coding uses the first level as the reference.
meta <- data.frame(sample_data(ps), check.names = FALSE)
sample_data(ps)[[group_var]] <- stats::relevel(
  factor(meta[[group_var]]),
  ref = reference
)
meta[[group_var]] <- sample_data(ps)[[group_var]]

covariates <- model_covariates(meta, snakemake@params$covariates)
design <- reformulate(c(covariates, group_var))

dds_input <- phyloseq_to_deseq2(ps, design)
full <- model.matrix(
  design,
  data = as.data.frame(colData(dds_input)),
  contrasts.arg = setNames(list("contr.treatment"), group_var)
)
colnames(full) <- make.names(colnames(full), unique = TRUE)
group_columns <- which(attr(full, "assign") == length(covariates) + 1L)

levels_to_test <- setdiff(levels(meta[[group_var]]), reference)
results_list <- vector("list", length(group_columns))
for (i in seq_along(group_columns)) {
  column <- group_columns[[i]]
  # Dropping this column constrains only the tested level to have the same effect as the reference.
  dds <- DESeq(
    dds_input,
    test = "LRT",
    full = full,
    reduced = full[, -column, drop = FALSE],
    fitType = "glmGamPoi",
    sfType = "poscounts",
    minReplicatesForReplace = Inf
  )
  results_list[[i]] <- results(
    dds,
    name = colnames(full)[[column]],
    cooksCutoff = FALSE
  )
}
names(results_list) <- contrast_name(levels_to_test, reference)

# The fitted object contains the last LRT; the named results contain all contrasts.
saveRDS(list(dds = dds, results = results_list), snakemake@output$rds)

# Long table: all features x all contrasts + taxonomy/annotation columns
long <- do.call(
  rbind,
  lapply(names(results_list), \(nm) {
    res <- as.data.frame(results_list[[nm]])
    data.frame(feature = rownames(res), contrast = nm, res, row.names = NULL)
  })
)
long <- long[, c(
  "feature",
  "contrast",
  "baseMean",
  "log2FoldChange",
  "lfcSE",
  "stat",
  "pvalue",
  "padj"
)]

if (!is.null(access(ps, "tax_table"))) {
  annot <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
  long <- cbind(
    long,
    annot[match(long$feature, rownames(annot)), , drop = FALSE],
    row.names = NULL
  )
}

write.table(long, snakemake@output$tsv, sep = "\t", quote = FALSE, row.names = FALSE)
