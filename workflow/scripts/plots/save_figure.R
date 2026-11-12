# -- public API ------------------------------------------------------------

#' Save a figure as PNG and PDF without touching the current device.
#'
#' @param plot A ggplot/patchwork object, or a function without arguments that
#'   draws base graphics.
#' @param name File name without extension.
#' @param dir Output directory, created if missing.
#' @param width,height Size in inches.
#' @param dpi Resolution of the PNG.
#' @return The two file paths, invisibly.
save_figure <- function(plot, name, dir, width = 8, height = 8, dpi = 300) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(dir, paste0(name, c(".png", ".pdf")))

  draw <- function() {
    if (is.function(plot)) plot() else print(plot)
  }

  # dev.off() activates the next open device, not the previous one: return to the caller's (e.g. knitr's) device
  prev_dev <- dev.cur()
  on.exit(if (prev_dev > 1) dev.set(prev_dev), add = TRUE)

  png(paths[1], width = width, height = height, units = "in", res = dpi, type = "cairo")
  tryCatch(draw(), finally = dev.off())

  cairo_pdf(paths[2], width = width, height = height)
  tryCatch(draw(), finally = dev.off())

  invisible(paths)
}
