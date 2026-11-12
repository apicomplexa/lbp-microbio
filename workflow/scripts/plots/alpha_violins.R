library(ggplot2)
library(ggpubr)
library(patchwork)

plot_alpha_violins <- function(df, x, y, plot_file = NULL, legend_title = NULL) {
  y_metrics <- if (length(y) == 1) y else y

  build_single_plot <- function(metric) {
    groups <- levels(factor(df[[x]]))
    tests <- test_results[test_results$metric == metric, , drop = FALSE]
    tests$label <- sprintf("FDR = %.3g", tests$p.adj)
    ymax <- max(df[[metric]], na.rm = TRUE)
    yrange <- diff(range(df[[metric]], na.rm = TRUE))
    tests$y.position <- ymax + seq_len(nrow(tests)) * if (yrange > 0) yrange * 0.08 else abs(ymax) * 0.08 + 0.1

    ggviolin(
      df,
      x = x,
      y = metric,
      fill = x,
      palette = hcl.colors(length(groups), palette = "Dark 3"),
      add = "boxplot"
    ) +
      stat_pvalue_manual(tests, label = "label") +
      labs(title = metric, x = legend_title %||% x, fill = legend_title %||% x) +
      theme(plot.title = element_text(hjust = 0.5, size = 12, face = "bold"))
  }

  tests <- lapply(y_metrics, function(metric) {
    groups <- levels(factor(df[[x]]))
    comp <- combn(groups, 2, simplify = FALSE)
    out <- do.call(
      rbind,
      lapply(comp, function(pair) {
        values <- df[df[[x]] %in% pair, , drop = FALSE]
        values[[x]] <- factor(values[[x]], levels = pair)
        test <- stats::wilcox.test(stats::reformulate(x, response = metric), data = values)
        data.frame(metric = metric, group1 = pair[[1]], group2 = pair[[2]], p = test$p.value)
      })
    )
    out$p.adj <- stats::p.adjust(out$p, method = "BH")
    out
  })
  test_results <- do.call(rbind, tests)
  plots <- lapply(y_metrics, build_single_plot)

  p <- if (length(plots) == 1) plots[[1]] else wrap_plots(plots, nrow = 1)

  plot(p)

  if (!is.null(plot_file) && plot_file != "") {
    width <- if (length(plots) == 1) 12 else 5 * length(plots)
    height <- if (length(plots) == 1) 12 else 5
    ggsave(plot_file, plot = p, width = width, height = height, dpi = 300)
    cat(sprintf("\nPlot saved to: %s\n", plot_file))
  }

  invisible(list(plot = p, tests = test_results))
}
