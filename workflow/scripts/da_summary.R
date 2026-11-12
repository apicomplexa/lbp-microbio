# Summarise DA results of one dataset/design: stacked MaAsLin2 runs, counts of significant features, DESeq2 overlap.
alpha <- snakemake@params$alpha
runs <- snakemake@params$runs

read_tsv <- \(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c(feature = "character"))
}
write_tsv <- \(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)

deseq2 <- read_tsv(snakemake@input$deseq2)
maaslin2 <- Map(\(path, run) cbind(run = run, read_tsv(path)), snakemake@input$maaslin2, runs) |>
  do.call(what = rbind)
rownames(maaslin2) <- NULL
write_tsv(maaslin2, snakemake@output$maaslin2)

# Only rows of the group variable carry a contrast
ma_group <- maaslin2[!is.na(maaslin2$contrast), ]
ds_sig <- deseq2[!is.na(deseq2$padj) & deseq2$padj < alpha, ]
ma_sig <- ma_group[!is.na(ma_group$qval) & ma_group$qval < alpha, ]

# -- number of significant features per (run, contrast), zeros included --
count_sig <- function(method, run, contrasts, sig) {
  data.frame(
    method = method,
    run = run,
    contrast = contrasts,
    n_significant = vapply(contrasts, \(ct) sum(sig$contrast == ct), integer(1)),
    row.names = NULL
  )
}
ds_contrasts <- unique(deseq2$contrast)
n_sig <- rbind(
  count_sig("DESeq2", "DESeq2", ds_contrasts, ds_sig),
  do.call(
    rbind,
    # DESeq2 contrasts come in factor-level order; MaAsLin2 lists them in q-value order
    lapply(runs, \(r) count_sig("MaAsLin2", r, ds_contrasts, ma_sig[ma_sig$run == r, ]))
  )
)
write_tsv(n_sig, snakemake@output$n_significant)

# -- features significant in both with the same direction of effect --
annot_cols <- setdiff(
  names(deseq2),
  c("feature", "contrast", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")
)
confirmed <- merge(
  ma_sig[, c("run", "contrast", "feature", "coef", "qval")],
  ds_sig[, c("contrast", "feature", "log2FoldChange", "padj", annot_cols)],
  by = c("contrast", "feature")
)
confirmed <- confirmed[sign(confirmed$coef) == sign(confirmed$log2FoldChange), ]
confirmed <- confirmed[order(match(confirmed$run, runs), confirmed$contrast, confirmed$padj), ]
confirmed <- confirmed[, c("run", "contrast", "feature", "coef", "qval", "log2FoldChange", "padj", annot_cols)]
write_tsv(confirmed, snakemake@output$overlap_features)

ma_n <- n_sig[n_sig$method == "MaAsLin2", ]
overlap <- data.frame(
  run = ma_n$run,
  contrast = ma_n$contrast,
  n_maaslin2 = ma_n$n_significant,
  n_deseq2 = n_sig$n_significant[match(ma_n$contrast, n_sig$contrast[n_sig$method == "DESeq2"])],
  n_overlap = mapply(\(r, ct) sum(confirmed$run == r & confirmed$contrast == ct), ma_n$run, ma_n$contrast)
)
write_tsv(overlap, snakemake@output$overlap)
