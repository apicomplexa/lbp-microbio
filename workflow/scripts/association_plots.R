source("workflow/scripts/plots/associations.R")
source("workflow/scripts/plots/save_figure.R")
pairs <- read.delim(snakemake@input$pairs, check.names = FALSE, colClasses = c(feature = "character"))
edges <- read.delim(snakemake@input$edges, check.names = FALSE, colClasses = c(feature = "character"))
nodes <- read.delim(snakemake@input$nodes, check.names = FALSE)
feature_type <- snakemake@params$feature_type
height <- max(7, min(45, 0.22 * length(unique(edges$feature)) + 3))
save_figure(
  association_network(edges, nodes, feature_type),
  "network",
  dirname(snakemake@output$network_png),
  15,
  height
)
save_figure(
  association_heatmap(pairs, edges, feature_type),
  "heatmap",
  dirname(snakemake@output$heatmap_png),
  12,
  height
)
