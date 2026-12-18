source("workflow/scripts/association_summary_utils.R")

read_tsv <- function(path) {
  read.delim(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    colClasses = c(feature = "character")
  )
}
write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}

runs <- unlist(snakemake@params$runs)
deseq2 <- read_tsv(snakemake@input$deseq2)
maaslin2 <- do.call(
  rbind,
  Map(
    function(path, run) cbind(run = run, read_tsv(path)),
    snakemake@input$maaslin2,
    runs
  )
)
result <- association_consensus(deseq2, maaslin2, runs, snakemake@params$alpha)

write_tsv(result$deseq2, snakemake@output$deseq2)
write_tsv(result$maaslin2, snakemake@output$maaslin2)
write_tsv(
  result$pairs[result$pairs$confirmed, , drop = FALSE],
  snakemake@output$overlap
)
