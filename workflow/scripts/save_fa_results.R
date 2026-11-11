suppressMessages(library(phyloseq))
suppressMessages(library(dplyr))

ps_raw <- readRDS(snakemake@input$ps_raw)

ko_out <- gzfile(snakemake@input$ko) |> read.table(sep = "\t", header = T, row.names = 1)
pathway_out <- gzfile(snakemake@input$pathways) |> read.table(sep = "\t", header = T, row.names = 1)

saveRDS(
  phyloseq(
    otu_table(snakemake@input$ko_out, TRUE),
    sample_data(ps_raw)
  ),
  snakemake@output$ps_ko
)

saveRDS(
  phyloseq(
    otu_table(snakemake@input$pathway_out, TRUE),
    sample_data(ps_raw)
  ),
  snakemake@output$ps_metacyc
)
