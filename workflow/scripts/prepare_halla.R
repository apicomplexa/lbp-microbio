# HAllA is unadjusted: one joint complete-case set across all configured markers.
source("workflow/scripts/association_utils.R")
bundle <- readRDS(snakemake@input$bundle)
values <- sapply(bundle$markers, function(marker) {
  value <- bundle$metadata[[marker]]
  if (bundle$marker_specs[[marker]]$transform == "LOG") {
    value <- log(value)
  }
  value
})
keep <- rowSums(!is.finite(values)) == 0
counts <- bundle$counts[keep, , drop = FALSE]
if (nrow(counts) < 3 || any(rowSums(counts) == 0)) {
  stop("Insufficient/nonempty HAllA samples")
}
relative <- counts / rowSums(counts)
variable <- apply(relative, 2, function(x) length(unique(x)) > 1)
relative <- relative[, variable, drop = FALSE]
values <- values[keep, , drop = FALSE]
values <- apply(values, 2, function(x) association_scale(x, "HAllA marker")$value)
rownames(values) <- rownames(counts)
write_matrix <- function(x, path) {
  tab <- data.frame(feature = rownames(x), x, check.names = FALSE)
  write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
write_matrix(t(relative), snakemake@output$genera)
write_matrix(t(values), snakemake@output$markers)
write.table(
  data.frame(
    sample = rownames(bundle$counts),
    included = keep,
    reason = ifelse(keep, "", "missing/nonfinite value in configured markers")
  ),
  snakemake@output$samples,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
