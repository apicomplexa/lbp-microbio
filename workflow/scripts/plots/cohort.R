# Cohort description: "Table 1"-style summary and distribution figures for chapter 1.
library(ggplot2)
library(patchwork)

# Median [IQR] of a numeric vector, e.g. "26.1 [23.4, 29.8]"
fmt_median_iqr <- function(x, digits = 1) {
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE)
  sprintf(
    "%s [%s, %s]",
    formatC(q[2], digits = digits, format = "f"),
    formatC(q[1], digits = digits, format = "f"),
    formatC(q[3], digits = digits, format = "f")
  )
}

# n (%) of every level of a categorical vector, as a named character vector ("level" -> "n (p%)")
fmt_n_pct <- function(x, levels = sort(unique(as.character(x)))) {
  n <- vapply(levels, \(l) sum(x == l, na.rm = TRUE), integer(1))
  setNames(sprintf("%d (%.0f%%)", n, 100 * n / length(x)), levels)
}

# Descriptive statistics of one group of samples: one row per characteristic
# vars: list(median = c(label = column, ...), count = c(label = column, ...)); levels of count variables come from `all`
cohort_column <- function(df, all, vars) {
  rows <- list(c(Characteristic = "N", Value = as.character(nrow(df))))
  for (lab in names(vars$count)) {
    v <- vars$count[[lab]]
    lv <- if (is.factor(all[[v]])) levels(all[[v]]) else sort(unique(as.character(all[[v]])))
    vals <- fmt_n_pct(df[[v]], lv)
    rows <- c(rows, lapply(lv, \(l) c(Characteristic = paste0(lab, ": ", l), Value = vals[[l]])))
  }
  for (lab in names(vars$median)) {
    rows <- c(
      rows,
      list(c(Characteristic = paste0(lab, ", median [IQR]"), Value = fmt_median_iqr(df[[vars$median[[lab]]]])))
    )
  }
  as.data.frame(do.call(rbind, rows))
}

# Table 1: Overall column and one column per level of every grouping in `groups`
# groups: named list, name = column prefix, value = grouping column of `meta`
cohort_table <- function(meta, groups, vars) {
  cols <- list(Overall = cohort_column(meta, meta, vars))
  for (g in names(groups)) {
    for (l in levels(meta[[groups[[g]]]])) {
      cols[[paste0(g, ": ", l)]] <- cohort_column(meta[meta[[groups[[g]]]] == l, , drop = FALSE], meta, vars)
    }
  }
  out <- data.frame(Characteristic = cols[[1]]$Characteristic, check.names = FALSE)
  for (n in names(cols)) {
    out[[n]] <- cols[[n]]$Value
  }
  out
}

# Cut points between consecutive ordered groups:
# midpoint between the largest value of a group and the smallest of the next
group_cuts <- function(x, group) {
  g <- factor(group)
  lo <- tapply(x, g, min, na.rm = TRUE)
  hi <- tapply(x, g, max, na.rm = TRUE)
  (hi[-nlevels(g)] + lo[-1]) / 2
}

# Histogram of x with vertical lines at the cut points of the tertile and median-split groupings
plot_lbp_distribution <- function(meta, x, tertile, half, xlab = x, log_x = TRUE, bins = 30) {
  cuts <- rbind(
    data.frame(cut = group_cuts(meta[[x]], meta[[tertile]]), type = "Tertile cuts"),
    data.frame(cut = group_cuts(meta[[x]], meta[[half]]), type = "Median split")
  )
  cuts$type <- factor(cuts$type, c("Tertile cuts", "Median split"))
  pal <- c("Tertile cuts" = "grey25", "Median split" = my_palette(3)[1])
  p <- ggplot(meta, aes(.data[[x]])) +
    geom_histogram(bins = bins, fill = "grey80", colour = "white") +
    geom_vline(data = cuts, aes(xintercept = cut, colour = type, linetype = type), linewidth = 0.8) +
    scale_colour_manual(values = pal, name = NULL) +
    scale_linetype_manual(values = c("Tertile cuts" = "dashed", "Median split" = "solid"), name = NULL) +
    labs(x = xlab, y = "Samples") +
    theme_bw() +
    theme(legend.position = "top")
  if (log_x) {
    p <- p + scale_x_log10()
  }
  p
}

# Age and BMI (violin + box + points) and sex (proportion bars) by group, for one grouping variable
cohort_panels <- function(meta, group, title, sex = "d_sex", age = "Host_age", bmi = "hcd_bmi") {
  lv <- levels(meta[[group]])
  pal <- setNames(my_palette(length(lv)), lv)
  num <- function(y, ylab) {
    ggplot(meta, aes(.data[[group]], .data[[y]], fill = .data[[group]])) +
      geom_violin(alpha = 0.6, colour = NA) +
      geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
      geom_jitter(width = 0.08, size = 0.7, alpha = 0.6) +
      scale_fill_manual(values = pal, guide = "none") +
      scale_x_discrete(labels = scales::label_wrap(8)) +
      labs(x = NULL, y = ylab) +
      theme_bw()
  }
  bars <- ggplot(meta, aes(.data[[group]], fill = .data[[sex]])) +
    geom_bar(position = "fill") +
    scale_fill_manual(values = c("grey70", "grey30"), name = "Sex") +
    scale_x_discrete(labels = scales::label_wrap(8)) +
    labs(x = NULL, y = "Proportion") +
    theme_bw()
  (num(age, "Age, years") | num(bmi, "BMI") | bars) + plot_annotation(title = title)
}

# Covariates by group for several designs, stacked vertically
# groups: named character vector, name = panel title, value = grouping column
plot_cohort_covariates <- function(meta, groups) {
  wrap_plots(lapply(names(groups), \(g) wrap_elements(full = cohort_panels(meta, groups[[g]], g))), ncol = 1)
}
