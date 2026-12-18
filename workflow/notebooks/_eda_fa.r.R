# -*- coding: utf-8 -*-
# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .R
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.7
#   kernelspec:
#     display_name: R
#     language: R
#     name: ir
# ---

# %% 
params <- list(
    ps_raw = "data/temp/ps_raw.rds",
    picrust_dir = "results/picrust2"
)
set.seed(8092003)

# %% 
suppressMessages(library(phyloseq))
suppressMessages(library(microbiome))
suppressMessages(library(dplyr))
suppressMessages(library(ggplot2))

# %% 
source("workflow/scripts/plots/plots_pallet.R")

# %% 
ps_raw <- readRDS(params$ps_raw)
sample_data(ps_raw)$is_lpb_normal <- ifelse(sample_data(ps_raw)$lpb_tertile == "Средний ЛПБ", "norm", "outer")
meta <- data.frame(sample_data(ps_raw))
read_pictust_res_tab <- function(path_to_file) {
    file.path(params$picrust_dir, path_to_file) |>
    gzfile() |>
    read.table(sep = "\t", header = T, row.names = 1)
}
ko_out <- read_pictust_res_tab("KO_metagenome_out/pred_metagenome_unstrat.tsv.gz")
ec_out <- read_pictust_res_tab("EC_metagenome_out/pred_metagenome_unstrat.tsv.gz")
metacyc_out <- read_pictust_res_tab("pathways_out/path_abun_unstrat.tsv.gz")

# %% 
head(ko_out)

# %% 
ps_ko <- phyloseq(
    otu_table(ko_out, TRUE),
    sample_data(ps_raw)
)
ps_mc <- phyloseq(
    otu_table(metacyc_out, TRUE),
    sample_data(ps_raw)
)

# %% 
suppressMessages(source("workflow/scripts/asv_vst_normalization.R"))
suppressMessages(source("workflow/scripts/plots/pcoa.R"))
suppressMessages(source("workflow/scripts/plots/dendrogram.R"))

# %% [markdown]
# # KO

# %% 
vst_res <- vst_normalization(ps_ko)
ps_vst_ko <- vst_res$ps_vst
euc_dist_ko <- vst_res$euclidean_dist

# %% 
plot_dendrogram(
    euc_dist_ko,
    ps_ko,
    taxa_rank = NA,
    n_taxa = 20,
    lpb_tertile, d_sex
)

# %% 
options(repr.plot.width = 10, repr.plot.height = 8)
ord_res <- plot_pcoa(ps_ko, euc_dist_ko,
    lpb_tertile,
    legend_title = "LPB tertile")
pcoa <- ord_res$pcoa

# %% 
scores <- as.data.frame(pcoa$points)
d2 <- mahalanobis(
    scores,
    colMeans(scores),
    cov(scores)
)
outliers <- which(
    d2 > qchisq(0.975, df = 2)
)

# %% 
if (length(names(outliers)) == 0) {
    "There is no outlier samples"
} else {
    names(outliers)
}

# %% 
library(vegan)


# %% 
lbp_beta <- betadisper(euc_dist_ko, sample_data(ps_ko)$lpb_tertile)
lbp_beta$group.distances |> t()

# %% 
anova(lbp_beta, by='margin')

# %% 
set.seed(08092003)
f <- euc_dist_ko ~ lpb_tertile + d_sex
(dc_pmnv <- adonis2(f, meta, by = "margin", permutations = how(nperm = 9999)))

# %% [markdown]
# # Metacyc

# %% 
vst_res <- vst_normalization(ps_mc)
ps_vst_mc <- vst_res$ps_vst
euc_dist_mc <- vst_res$euclidean_dist

# %% 
plot_dendrogram(
    euc_dist_mc,
    ps_mc,
    taxa_rank = NA,
    n_taxa = 20,
    lpb_tertile, d_sex
)

# %% 
options(repr.plot.width = 10, repr.plot.height = 8)
ord_res <- plot_pcoa(ps_mc, euc_dist_ko,
    lpb_tertile,
    legend_title = "LPB tertile")
pcoa <- ord_res$pcoa

# %% [markdown]
# # Construct Pathway to KO .tsv from .keg

# %% 
source("workflow/scripts/ko_to_pathways.R")
ko_pathway <- read_ko_pathway_table("resources/keg2ko.tsv")
kegg_meta <- read_ko_pathway_table("resources/kegg_meta.tsv")
kegg_uhm <- uhm_aggregate(ko_out, ko_pathway)

# Taxa of ps_kegg are pathways (one row each), so tax_table is Category -> Subcategory -> Pathway.
# A KO can belong to several pathways, so KO cannot be a tax_table level here.
pw <- kegg_meta[match(rownames(kegg_uhm), kegg_meta[["Pathway ID"]]), ]
kegg_tax <- data.frame(
    Category = pw[["Category name"]],
    Subcategory = pw[["Subcategory name"]],
    Pathway = pw[["Pathway name"]],
    row.names = rownames(kegg_uhm)
) |> as.matrix()
ps_kegg <- phyloseq(otu_table(kegg_uhm, TRUE), tax_table(kegg_tax), sample_data(ps_raw))

# %% [markdown]
# Exclude category `09160 Human Diseases`

# %% 
ps_kegg <- subset_taxa(ps_kegg, Category != "Human Diseases")
ps_kegg

# %% [markdown]
# # KEGG pathways

# %% 
pathways_meta <- read.table(
    "resources/kegg_meta.tsv",
    TRUE,
    sep = "\t",
    row.names = "Pathway.ID",
    colClasses = "character")

# %% 
vst_res <- vst_normalization(ps_kegg)
ps_vst_kg <- vst_res$ps_vst
euc_dist_kg <- vst_res$euclidean_dist

# %% 
plot_dendrogram(
    euc_dist_kg,
    ps_kegg,
    taxa_rank = NA,
    n_taxa = 20,
    lpb_tertile, d_sex
)

# %% [markdown]
# Let's test also LPB normal vs. 2 others tertiles

# %% 
plot_dendrogram(
    euc_dist_kg,
    ps_kegg,
    taxa_rank = NA,
    n_taxa = 20,
    is_lpb_normal, d_sex
)

# %% 
options(repr.plot.width = 10, repr.plot.height = 8)
ord_res <- plot_pcoa(ps_kegg, euc_dist_kg,
    lpb_tertile,
    legend_title = "LPB tertile")
pcoa <- ord_res$pcoa

# %% 
options(repr.plot.width = 10, repr.plot.height = 8)
ord_res <- plot_pcoa(ps_kegg, euc_dist_kg,
    is_lpb_normal,
    legend_title = "LPB tertile")

# %% 
set.seed(08092003)
f <- euc_dist_kg ~ lpb_tertile + d_sex
(dc_pmnv <- adonis2(f, meta, by = "margin", permutations = how(nperm = 9999)))

# %% 
set.seed(08092003)
f <- euc_dist_kg ~ is_lpb_normal + d_sex
(dc_pmnv <- adonis2(f, meta, by = "margin", permutations = how(nperm = 9999)))

# %% 
suppressMessages(library(DESeq2))

# %% 
deseq_counts <- phyloseq_to_deseq2(ps_kegg,  ~ lpb_tertile + d_sex)
deseq_counts <- estimateSizeFactors(deseq_counts, type = "poscounts")
dds <- DESeq(deseq_counts, test="Wald", fitType="parametric")

# %% 
deseq_counts <- phyloseq_to_deseq2(ps_kegg,  ~ is_lpb_normal + d_sex)
deseq_counts <- estimateSizeFactors(deseq_counts, type = "poscounts")
dds_2 <- DESeq(deseq_counts, test="Wald", fitType="parametric")

# %% 
resultsNames(dds)
resultsNames(dds_2)

# %% 
res <- results(dds, cooksCutoff = FALSE)
alpha <- 0.05
dsq_sign <- data.frame(res[which(res$padj < alpha), ])
dsq_sign <- cbind(dsq_sign, pathways_meta[rownames(dsq_sign), ])
head((dsq_sign[order(dsq_sign$padj, decreasing = FALSE),]))

res2 <- results(dds_2, cooksCutoff = FALSE)
dsq_sign2 <- data.frame(res2[which(res2$padj < alpha), ])
dsq_sign2 <- cbind(dsq_sign2, pathways_meta[rownames(dsq_sign2), ])
head((dsq_sign2[order(dsq_sign2$padj, decreasing = FALSE),]))

# %% 
library(ggplot2)
library(ggpubr)

# %% 
plot_dsq_res <- function(sigtab) {
    scale_fill_discrete <- function(palname = "Set1", ...) {
    scale_fill_brewer(palette = palname, ...)
}
    color_cond <- sigtab$Subcategory.name
    y_cond <- sigtab$Pathway.name

    x <- tapply(sigtab$log2FoldChange, color_cond, function(x) max(x))
    x <- sort(x, TRUE)
    sigtab$Category.name <- factor(as.character(color_cond), levels=names(x))
    # Genus order
    x <- tapply(sigtab$log2FoldChange, y_cond, function(x) max(x))
    x <- sort(x, TRUE)
    sigtab$Subcategory.name <- factor(as.character(y_cond), levels=names(x))

    options(repr.plot.width = 8, repr.plot.height = 12)
    ggdotchart(
        sigtab,
        y = "log2FoldChange",
        x = "Subcategory.name",
        group = "Category.name",
        color = "Category.name",
        sorting = "descending",
        palette = my_palette(length(unique(sigtab$Category.name))),
        add = "segments",
        rotate = T,
        dot.size = 6,
    ) +
        geom_hline(yintercept = 0, color = "lightgray")
}
plot_dsq_res(dsq_sign)
plot_dsq_res(dsq_sign2)

# %% 
library(tibble)
library(ggrepel)

# %% 
alpha <- 0.05
plot_volcano <- function(res) {
res_df <- as.data.frame(res) |>
rownames_to_column("ASV") |>
arrange(padj)

# Удаление NA
res_df <- res_df %>%
    filter(!is.na(padj))

# Категории значимости
res_df <- res_df |>
    mutate(
        significance = case_when(
            padj < alpha & log2FoldChange > 1 ~ "Up",
            padj < alpha & log2FoldChange < -1 ~ "Down",
            TRUE ~ "NS"
        )
    )

p_volcano <- ggplot(
    res_df,
    aes(
        x = log2FoldChange,
        y = -log10(padj),
        color = significance
    )
) +
    geom_point(alpha = 0.7, size = 2) +

    scale_color_manual(values = c(
        "Up" = "firebrick",
        "Down" = "steelblue",
        "NS" = "grey70"
    )) +

    geom_vline(xintercept = c(-1, 1),
               linetype = "dashed") +

    geom_hline(yintercept = -log10(alpha),
               linetype = "dashed") +

    geom_text_repel(
        data = subset(res_df, padj < alpha),
        aes(label = ASV),
        size = 3,
        max.overlaps = 20
    ) +

    theme_bw() +

    labs(
        title = "Differential abundance volcano plot",
        x = "log2 Fold Change",
        y = "-log10 adjusted p-value"
    )
options(repr.plot.width = 8, repr.plot.height = 8)
p_volcano
}
plot_volcano(res)
plot_volcano(res2)

# %% [markdown]
# # Maaslin2

# %% 
library(Maaslin2)

# %% 
pathways_counts <- data.frame(otu_table(ps_kegg))
if (taxa_are_rows(ps_kegg)) {
    pathways_counts <- t(pathways_counts)
}

# %% 
run_params <- list(
    list(model = "LM", norm = c("TSS", "CLR"), tr = c("LOG", "NONE")),
    list(model = "CPLM", norm = c("TSS", "CSS", "TMM"), tr = "NONE")
)

run_params <- do.call(
    c,
    lapply(run_params, function(p) {
        grid <- expand.grid(norm = p$norm, tr = p$tr, stringsAsFactors = FALSE)
        lapply(seq_len(nrow(grid)), function(i) list(model = p$model, norm = grid$norm[i], tr = grid$tr[i]))
    })
)

# %% 
set.seed(08092003)

mslr_list <- lapply(run_params, function(p) {
    out_dir <- file.path("data/temp/maaslin2/kegg", paste(p$model, p$norm, p$tr, sep = "_"))
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    Maaslin2(
        pathways_counts,
        meta,
        out_dir,
        fixed_effects = c("lpb_tertile", "d_sex"),
        reference = c("lpb_tertile,Средний ЛПБ"),
        min_prevalence = 0,
        analysis_method = p$model,
        normalization = p$norm,
        transform = p$tr,
        standardize = FALSE,
        cores = 5
    )
})
names(mslr_list) <- vapply(run_params, function(p) paste(p$model, p$norm, p$tr, sep = "_"), character(1))

# %% 
mslr_list_sign <- lapply(mslr_list, function(mslr) {
    r <- mslr$results
    r[r$metadata == "lpb_tertile" & r$qval <= alpha, ]
})

# %% 
names(mslr_list)

# %% 
lapply(mslr_list_sign, function(mslr) {
    length(mslr$qval)
})

# %% 
mslr_list_sign[['CPLM_TMM_NONE']]

# %% 
r <- mslr$results
summary(mslr_sign <- r[r$metadata == "lpb_tertile", ])

# %% 
