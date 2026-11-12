library(ggplot2)
library(patchwork)

#' Adapt individually exported DA plots for the shared report figures.
#' The standalone plots retain their original dimensions and styling.
plot_da_panels <- function(plots, titles, ncol, kind = c("volcano", "dotchart"), groups = NULL, wrap_width = 26) {
  kind <- match.arg(kind)
  if (!is.null(groups)) {
    colours <- setNames(my_palette(length(groups)), groups)
  }
  first_plot <- which(!vapply(plots, is.null, logical(1)))[1]
  panels <- lapply(seq_along(plots), function(i) {
    p <- plots[[i]]
    if (is.null(p)) {
      return(
        ggplot() +
          annotate("text", x = 0, y = 0, label = "No significant features", size = 3) +
          xlim(-1, 1) +
          ylim(-1, 1) +
          theme_void() +
          labs(title = titles[i]) +
          theme(plot.title = element_text(size = 10))
      )
    }
    p <- p +
      labs(title = titles[i]) +
      theme_bw(base_size = 9) +
      theme(plot.title = element_text(size = 10), legend.position = "bottom")
    if (kind == "volcano") {
      # Small panels need smaller points and labels; the exported individual plot is unchanged.
      p$layers[[1]]$aes_params$size <- 1
      label_layer <- length(p$layers)
      p$layers[[label_layer]]$aes_params$size <- 2.2
      p$layers[[label_layer]]$show.legend <- FALSE
      p$layers[[label_layer]]$geom_params$seed <- 1
      p$layers[[label_layer]]$geom_params$max.time <- 2
      p$layers[[label_layer]]$geom_params$max.iter <- 20000
      p$layers[[label_layer]]$geom_params$force <- 2
      labels <- head(p$layers[[label_layer]]$data, 10)
      labels$label <- vapply(
        labels$label,
        function(x) {
          paste(strwrap(x, width = 25), collapse = "\n")
        },
        character(1)
      )
      p$layers[[label_layer]]$data <- labels
      p <- suppressMessages(
        p +
          scale_color_manual(
            values = c(Up = "firebrick", Down = "steelblue", NS = "grey70"),
            limits = c("Down", "NS", "Up"),
            drop = FALSE
          )
      ) +
        labs(colour = NULL)
    } else {
      # ggpubr rotates the coordinates, so the feature labels still use the x scale.
      p <- p +
        scale_x_discrete(labels = function(x) {
          vapply(
            x,
            function(s) {
              paste(strwrap(s, width = wrap_width), collapse = "\n")
            },
            character(1)
          )
        }) +
        labs(x = NULL, y = "log2 fold change") +
        theme(axis.text.y = element_text(size = 8))
      if (length(groups) > 1) {
        p <- suppressMessages(
          p +
            scale_color_manual(values = colours, limits = groups, drop = FALSE)
        ) +
          guides(colour = guide_legend(nrow = ceiling(length(groups) / 3), byrow = TRUE))
      } else {
        p <- p + guides(colour = "none")
      }
    }
    # The first panel supplies the shared legend, including categories present only elsewhere.
    for (j in seq_along(p$layers)) {
      if (inherits(p$layers[[j]]$geom, "GeomPoint")) p$layers[[j]]$show.legend <- TRUE
    }
    if (i != first_plot) {
      p <- p + guides(colour = "none")
    }
    p
  })
  patchwork::wrap_plots(panels, ncol = ncol, guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") &
    theme(legend.position = "bottom", plot.tag = element_text(size = 11, face = "bold"))
}
