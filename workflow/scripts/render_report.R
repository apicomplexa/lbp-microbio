# Render workflow/reports/report.qmd to HTML and Typst PDF.
# The report reads its inputs and params from the `snakemake` object saved here, so it uses the
# same paths as the rule. Re-rendering by hand after one workflow run:
#   pixi run -e eda-and-dev quarto render workflow/reports/report.qmd

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "output")
sink(log, type = "message")

# A plain list, so the report can read it without the Snakemake S4 class: sm$input$x, sm$params$x, sm$output$x
sm <- list(
  input = as.list(snakemake@input),
  output = as.list(snakemake@output),
  params = as.list(snakemake@params)
)
saveRDS(sm, snakemake@output$snakemake)
dir.create(snakemake@output$figures, recursive = TRUE, showWarnings = FALSE)

qmd <- snakemake@input$qmd
status <- system2(
  "quarto",
  c("render", qmd, "-P", paste0("snakemake:", snakemake@output$snakemake)),
  stdout = "",
  stderr = ""
)
if (status != 0) {
  stop("quarto render failed with status ", status)
}

# Quarto writes the outputs next to the .qmd
rendered <- paste0(sub("\\.qmd$", "", qmd), c(".html", ".pdf"))
stopifnot(all(file.exists(rendered)))
dir.create(dirname(snakemake@output$html), recursive = TRUE, showWarnings = FALSE)
file.rename(rendered, c(snakemake@output$html, snakemake@output$pdf)) |> invisible()
