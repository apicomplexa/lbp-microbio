# Helpers shared by the differential-abundance chapters of the report (_03_*.qmd, _05_*.qmd).
# They only read the tables written by rules DESeq2 / DaSummary through `da_table()` (defined in report.qmd)
# and use `alpha`, `lfc_threshold`, `top_n`, `fig_dir`, `kable_p()` from the report setup chunk.

library(dplyr)

source("workflow/scripts/plots/da_panels.R")

# -- private helpers -------------------------------------------------------

.da_unclassified <- function(x) ifelse(is.na(x) | x == "", "Unclassified", x)

.da_slug <- function(contrast) tolower(sub(" .*$", "", contrast))

.da_note_none <- function() cat("No features with padj < ", alpha, ".\n\n", sep = "")

# Columns of the top-N tables per dataset
.da_table_cols <- list(
  asv = c("feature", "genus", "phylum"),
  genus = c("label", "phylum"),
  ko = c("feature", "Symbol", "Name"),
  kegg = c("feature", "Pathway", "Subcategory")
)

# -- public API ------------------------------------------------------------

#' Add readable `label` and `group` columns used by volcano plots, dot charts and tables.
#'
#' asv: "<genus> (<ASV id>)" / phylum; genus: genus / phylum; ko: "<symbol> (<KO id>)" / contrast;
#' kegg: Pathway / Subcategory.
da_annotate <- function(df, dataset) {
  df <- switch(
    dataset,
    asv = df |> mutate(label = paste0(.da_unclassified(genus), " (", feature, ")"), group = .da_unclassified(phylum)),
    genus = df |> mutate(label = genus, group = .da_unclassified(phylum)),
    ko = df |>
      mutate(
        label = ifelse(is.na(Symbol) | Symbol == "", feature, paste0(Symbol, " (", feature, ")")),
        group = contrast
      ),
    kegg = df |> mutate(label = Pathway, group = .da_unclassified(Subcategory)),
    stop("Unknown dataset: ", dataset)
  )
  df
}

#' DESeq2 results of one contrast with `label` / `group` columns, features without padj removed.
da_deseq2_res <- function(dataset, design, contrast) {
  da_table(dataset, design, "deseq2") |>
    filter(.data$contrast == !!contrast, !is.na(padj)) |>
    da_annotate(dataset)
}

#' Significant features (padj < alpha) of a results table, most significant first.
da_significant <- function(res) {
  res |> filter(padj < alpha) |> arrange(padj)
}

#' Volcano plot of one contrast, shown and saved.
da_volcano <- function(dataset, design, contrast, prefix = "da") {
  res <- da_deseq2_res(dataset, design, contrast)
  p <- plot_volcano(res, alpha, lfc_threshold, label = "label", title = contrast)
  save_figure(p$plot, paste(prefix, dataset, design, "volcano", .da_slug(contrast), sep = "_"), fig_dir, 7, 6)
  invisible(p)
}

#' Dot chart of the `top_n` most significant features of one contrast, shown and saved.
da_dotchart <- function(dataset, design, contrast, prefix = "da") {
  sig <- da_significant(da_deseq2_res(dataset, design, contrast))
  if (nrow(sig) == 0) {
    return(invisible(NULL))
  }
  sig <- head(sig, top_n)
  p <- plot_da_dotchart(sig, label = "label", group = "group", legend_title = NULL, title = contrast)
  save_figure(
    p$plot,
    paste(prefix, dataset, design, "dotchart", .da_slug(contrast), sep = "_"),
    fig_dir,
    8,
    da_dot_height(nrow(sig))
  )
  invisible(p)
}

#' Figure height (inches) of a dot chart with `n` features.
da_dot_height <- function(n) max(3, 1.5 + 0.28 * min(n, top_n))

#' Print the `top_n` most significant DESeq2 features of one contrast as a table (or a note when there are none).
da_top_table <- function(dataset, design, contrast) {
  res <- da_deseq2_res(dataset, design, contrast)
  sig <- da_significant(res)
  if (nrow(sig) == 0) {
    return(.da_note_none())
  }
  cols <- intersect(.da_table_cols[[dataset]], names(sig))
  out <- sig |>
    head(top_n) |>
    select(all_of(cols), baseMean, log2FoldChange, padj)
  cat(sprintf("%d of %d tested features with padj < %s; top %d by padj:\n\n", nrow(sig), nrow(res), alpha, nrow(out)))
  print(kable_p(out))
  cat("\n\n")
}

#' Contrasts in the shared figures: the tertile design (levels other than the reference against it) and the median
#' split (High vs Low). Contrast strings match the result tables; titles are display names.
da_panel_contrasts <- function() {
  tertile_levels <- c("Low LBP", "High LBP")
  stopifnot(!references[["tertile"]] %in% tertile_levels)
  data.frame(
    design = c("tertile", "tertile", "binary_median"),
    contrast = c(
      contrast_name(tertile_levels, references[["tertile"]]),
      contrast_name("High LBP", references[["binary_median"]])
    ),
    title = c("Low vs Normal", "High vs Normal", "Above vs below median")
  )
}

#' Height (inches) of a volcano figure with one row of panels per dataset.
da_volcano_panel_height <- function(n_datasets) 1.2 + 3 * n_datasets

# Existing plot helpers print as well as return their plot. Use a temporary null device
# while exporting the individual plots, then print only the assembled report figure.
.da_without_drawing <- function(fun) {
  previous <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (previous > 1) grDevices::dev.set(previous)
  })
  fun()
}

#' One volcano figure: datasets in rows and the contrasts of `da_panel_contrasts()` in columns.
da_volcano_panels <- function(datasets, labels, prefix = "da") {
  specs <- da_panel_contrasts()
  plots <- list()
  titles <- character()
  for (i in seq_along(datasets)) {
    for (j in seq_len(nrow(specs))) {
      p <- .da_without_drawing(function() {
        da_volcano(datasets[i], specs$design[j], specs$contrast[j], prefix)
      })
      plots[[length(plots) + 1]] <- p$plot
      titles <- c(titles, paste(labels[i], specs$title[j], sep = "\n"))
    }
  }
  p <- plot_da_panels(plots, titles, ncol = 3, kind = "volcano")
  save_figure(p, paste0(prefix, "_volcano_panels"), fig_dir, 8, da_volcano_panel_height(length(datasets)))
  print(p)
  invisible(p)
}

#' Height of a shared dot-chart figure, keeping empty panels compact.
da_dotchart_panel_height <- function(dataset, vertical = FALSE) {
  specs <- da_panel_contrasts()
  n <- vapply(
    seq_len(nrow(specs)),
    function(j) {
      min(nrow(da_significant(da_deseq2_res(dataset, specs$design[j], specs$contrast[j]))), top_n)
    },
    numeric(1)
  )
  if (vertical) {
    min(10, sum(ifelse(n == 0, 1.3, 1.5 + 0.28 * n)))
  } else {
    max(3, 1.7 + 0.28 * max(n))
  }
}

#' One dot-chart figure for a dataset, including an explicit empty panel where needed.
da_dotchart_panels <- function(dataset, prefix = "da", vertical = FALSE) {
  specs <- da_panel_contrasts()
  plots <- vector("list", nrow(specs))
  groups <- character()
  for (j in seq_len(nrow(specs))) {
    sig <- head(da_significant(da_deseq2_res(dataset, specs$design[j], specs$contrast[j])), top_n)
    groups <- union(groups, as.character(sig$group))
    p <- .da_without_drawing(function() {
      da_dotchart(dataset, specs$design[j], specs$contrast[j], prefix)
    })
    plots[j] <- list(if (is.null(p)) NULL else p$plot)
  }
  # KO colour denotes contrast, already given by each panel title; omit its legend.
  if (dataset == "ko") {
    groups <- NULL
  }
  p <- plot_da_panels(
    plots,
    if (vertical) specs$title else sub(" vs ", " vs\n", specs$title),
    ncol = if (vertical) 1 else 3,
    kind = "dotchart",
    groups = sort(groups),
    wrap_width = if (vertical) 60 else 24
  )
  height <- da_dotchart_panel_height(dataset, vertical)
  save_figure(p, paste(prefix, dataset, "dotchart_panels", sep = "_"), fig_dir, 8, height)
  print(p)
  invisible(p)
}

#' Markdown with per-contrast DESeq2 tables; grouped figures appear once in each chapter.
da_deseq2_md <- function(dataset, design, prefix = "da", what = "features") {
  contrasts <- unique(da_table(dataset, design, "deseq2")$contrast)
  out <- vapply(
    contrasts,
    function(ct) {
      id <- paste(prefix, dataset, design, .da_slug(ct), sep = "-")
      txt <- c(
        sprintf("**%s**\n", ct),
        sprintf('```{r %s-table, results="asis"}\nda_top_table("%s", "%s", "%s")\n```\n', id, dataset, design, ct)
      )
      paste(knitr::knit_child(text = txt, envir = knitr::knit_global(), quiet = TRUE), collapse = "\n")
    },
    character(1)
  )
  paste(out, collapse = "\n\n")
}

#' Number of significant features per method / run (rows) and contrast (columns).
da_n_significant_wide <- function(dataset, design) {
  da_table(dataset, design, "n_significant") |>
    tidyr::pivot_wider(names_from = contrast, values_from = n_significant) |>
    arrange(method != "DESeq2", run)
}

#' Concordance between MaAsLin2 runs and DESeq2: counts per run and contrast.
da_overlap_wide <- function(dataset, design) {
  da_table(dataset, design, "overlap") |>
    arrange(contrast, run)
}

#' Features confirmed by DESeq2 and at least one MaAsLin2 run (same contrast, same sign), top N per contrast.
#' Ordered by the number of confirming runs, then by DESeq2 padj.
da_confirmed_top <- function(dataset, design) {
  of <- da_table(dataset, design, "overlap_features")
  if (nrow(of) == 0) {
    return(of)
  }
  of |>
    da_annotate(dataset) |>
    group_by(contrast, feature, label) |>
    summarise(
      n_runs = n(),
      log2FoldChange = first(log2FoldChange),
      padj = first(padj),
      min_qval = min(qval),
      .groups = "drop"
    ) |>
    arrange(contrast, desc(n_runs), padj) |>
    group_by(contrast) |>
    slice_head(n = top_n) |>
    ungroup()
}

#' Print confirmed features for one dataset and design.
da_maaslin2_tables <- function(dataset, design) {
  conf <- da_confirmed_top(dataset, design)
  if (nrow(conf) == 0) {
    cat("No features confirmed by both methods.\n\n")
  } else {
    cat(sprintf("Features confirmed by DESeq2 and MaAsLin2 (up to %d per contrast):\n\n", top_n))
    print(kable_p(conf))
    cat("\n\n")
  }
}
