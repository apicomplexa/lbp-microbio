library(ggplot2)
library(ggrepel)

# -- public API ------------------------------------------------------------

#' Volcano plot of one differential-abundance contrast.
#'
#' @param res data.frame with effect size, adjusted p-value and label columns.
#' @param alpha Adjusted p-value threshold.
#' @param lfc_threshold Absolute effect size threshold.
#' @param effect,padj,label Names of the effect size, adjusted p-value and label columns.
#' @param title Plot title.
plot_volcano <- function(
  res,
  alpha,
  lfc_threshold = 1,
  effect = "log2FoldChange",
  padj = "padj",
  label = "feature",
  title = "Differential abundance volcano plot"
) {
  res_df <- as.data.frame(res)
  res_df <- res_df[!is.na(res_df[[padj]]), , drop = FALSE]
  res_df <- res_df[order(res_df[[padj]]), , drop = FALSE]

  res_df$significance <- "NS"
  is_sig <- res_df[[padj]] < alpha
  res_df$significance[is_sig & res_df[[effect]] > lfc_threshold] <- "Up"
  res_df$significance[is_sig & res_df[[effect]] < -lfc_threshold] <- "Down"

  p <- ggplot(
    res_df,
    aes(
      x = .data[[effect]],
      y = -log10(.data[[padj]]),
      color = significance
    )
  ) +
    geom_point(alpha = 0.7, size = 2) +
    scale_color_manual(
      values = c("Up" = "firebrick", "Down" = "steelblue", "NS" = "grey70")
    ) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dashed") +
    geom_hline(yintercept = -log10(alpha), linetype = "dashed") +
    geom_text_repel(
      data = res_df[is_sig, , drop = FALSE],
      aes(label = .data[[label]]),
      size = 3,
      max.overlaps = 20
    ) +
    theme_bw() +
    labs(
      title = title,
      x = "log2 Fold Change",
      y = "-log10 adjusted p-value"
    )

  print(p)

  invisible(list(plot = p, data = res_df))
}
