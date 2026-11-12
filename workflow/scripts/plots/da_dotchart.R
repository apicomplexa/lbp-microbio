library(ggplot2)
library(ggpubr)

source("workflow/scripts/plots/plots_pallet.R")

# -- private helpers -------------------------------------------------------

.dotchart_order_levels <- function(values, effect) {
  # Levels ordered by the maximum effect inside each level, largest first.
  max_effect <- tapply(effect, values, max)
  names(sort(max_effect, decreasing = TRUE))
}

# -- public API ------------------------------------------------------------

#' Dot chart of significant differential-abundance features.
#'
#' @param sigtab data.frame of significant features, one row per feature.
#' @param effect Name of the effect size column (y axis).
#' @param label Name of the column used for the feature labels (x axis, rotated).
#' @param group Name of the column used for colour and grouping.
#' @param legend_title Legend title, defaults to `group`.
#' @param title Optional plot title.
plot_da_dotchart <- function(
  sigtab,
  effect = "log2FoldChange",
  label,
  group,
  legend_title = NULL,
  title = NULL
) {
  if (is.null(sigtab) || nrow(sigtab) == 0) {
    message("No significant features to plot.")
    return(invisible(list(plot = NULL)))
  }

  sigtab <- as.data.frame(sigtab)
  sigtab[[group]] <- factor(
    as.character(sigtab[[group]]),
    levels = .dotchart_order_levels(sigtab[[group]], sigtab[[effect]])
  )
  sigtab[[label]] <- factor(
    as.character(sigtab[[label]]),
    levels = .dotchart_order_levels(sigtab[[label]], sigtab[[effect]])
  )

  p <- ggdotchart(
    sigtab,
    y = effect,
    x = label,
    group = group,
    color = group,
    sorting = "descending",
    palette = my_palette(nlevels(sigtab[[group]])),
    add = "segments",
    rotate = TRUE,
    dot.size = 6
  ) +
    geom_hline(yintercept = 0, color = "lightgray") +
    labs(color = legend_title %||% group, title = title)

  print(p)

  invisible(list(plot = p))
}
