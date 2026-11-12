source("workflow/scripts/asv_vst_normalization.R")

# Returns the vst_normalization() result: ps_vst and euclidean_dist.
saveRDS(vst_normalization(readRDS(snakemake@input$ps)), snakemake@output$vst)
