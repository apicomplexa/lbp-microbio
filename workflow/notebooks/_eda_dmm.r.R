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
    ps_asv = "data/temp/ps/ps_asv.rds",
    ps_genus = "data/temp/ps/ps_genus.rds"
)
set.seed(8092003)

# %% 
library(phyloseq)
library(dplyr)
library(microbiome)
library(DirichletMultinomial)

# %% 
ps_asv <- readRDS(params$ps_asv)
ps_genus <- readRDS(params$ps_genus)

ps_core_genus <- microbiome::core(
    ps_genus,
    detection = 1,
    prevalence = 0.05
    )

# %% 
.qualitative <- DirichletMultinomial:::.qualitative

# %% 
counts_tab <- otu_table(ps_core_genus) |> t()

# %% 
fit <- lapply(1:8,
    dmn,
    count = counts_tab,
    verbose = FALSE
)

# %% 
lplc <- sapply(fit, laplace)
plot(lplc, type="b", xlab="Number of Dirichlet Components", ylab="Model Fit")


# %% 
(best <- fit[[3]])

# %% 
sample_data(ps_core_genus)$dmm_cluster <- factor(mixture(best, assign = T))

# %% 
xtab <- xtabs(~ lbp_tertile + dmm_cluster, data = data.frame(sample_data(ps_core_genus)))
xtab

# %% 
chisq.test(xtab, simulate.p.value = T)

# %% 
fisher.test(xtab)

# %% 
f <- dmm_cluster ~ lbp_tertile + d_sex
model <- nnet::multinom(f, data = data.frame(sample_data(ps_core_genus)))

# %% 
car::Anova(model, type="III")

# %% 
(best <- fit[[2]])
sample_data(ps_core_genus)$dmm_cluster_bin <- factor(mixture(best, assign = T))
xtab_bin <- xtabs(~ lbp_normal + dmm_cluster_bin, data = data.frame(sample_data(ps_core_genus)))
xtab_bin

# %% 
chisq.test(xtab_bin, simulate.p.value = T)
fisher.test(xtab_bin)
model <- nnet::multinom(dmm_cluster_bin ~ lbp_normal + d_sex, data = data.frame(sample_data(ps_core_genus)))
car::Anova(model, type="III")

# %% 
source("workflow/scripts/asv_vst_normalization.R")
source("workflow/scripts/plots/pcoa.R")

# %% 
vst <- vst_normalization(ps_core_genus)
ps_vst_core_genus <- vst$ps_vst
euc_dist_core_genus <- vst$euclidean_dist

plot_pcoa(
    ps_vst_core_genus,
    euc_dist_core_genus,
    dmm_cluster,
    legend_title="DMM")

# %% [markdown]
# ### Top genera within each DMM cluster
#
# One stacked bar per DMM cluster: its top 10 genera ranked by mean sample relative abundance,
# with all remaining genera combined in white. A genus has the same color across clusters.
# Relative abundance is calculated over the retained taxa in `ps_core_genus`, before selecting the top genera.
# Unclassified genera are excluded from the top genera and included in Other genera.
#
# Segments representing at least 5% are labeled with their percentage.
#

# %% 
library(ggplot2)

top_n_genera <- 10L
label_min_proportion <- 0.05
ps_core_genus_rel <- transform_sample_counts(ps_core_genus, function(x) x / sum(x))

genus_cluster_abundance <- psmelt(ps_core_genus_rel) |>
  dplyr::mutate(
    genus_label = dplyr::if_else(
      is.na(genus) | trimws(as.character(genus)) == "",
      paste0("Unclassified (", OTU, ")"),
      as.character(genus)
    )
  ) |>
  dplyr::group_by(Sample, dmm_cluster, genus_label) |>
  dplyr::summarise(relative_abundance = sum(Abundance), .groups = "drop") |>
  dplyr::group_by(dmm_cluster, genus_label) |>
  dplyr::summarise(mean_relative_abundance = mean(relative_abundance), .groups = "drop")

top_genera_by_cluster <- genus_cluster_abundance |>
  dplyr::filter(!grepl("^unclassified", trimws(genus_label), ignore.case = TRUE)) |>
  dplyr::group_by(dmm_cluster) |>
  dplyr::slice_max(mean_relative_abundance, n = top_n_genera, with_ties = FALSE) |>
  dplyr::ungroup()

other_genera_by_cluster <- genus_cluster_abundance |>
  dplyr::anti_join(top_genera_by_cluster, by = c("dmm_cluster", "genus_label")) |>
  dplyr::group_by(dmm_cluster) |>
  dplyr::summarise(mean_relative_abundance = sum(mean_relative_abundance), .groups = "drop") |>
  dplyr::mutate(genus_label = "Other genera")

genus_levels <- unique(top_genera_by_cluster$genus_label)
genus_colors <- c(
  setNames(grDevices::hcl.colors(length(genus_levels), palette = "Dark 3"), genus_levels),
  "Other genera" = "white"
)

genus_cluster_plot_data <- dplyr::bind_rows(top_genera_by_cluster, other_genera_by_cluster) |>
  dplyr::mutate(genus_label = factor(genus_label, levels = c(genus_levels, "Other genera")))

p_top_genera_dmm <- ggplot(
  genus_cluster_plot_data,
  aes(x = dmm_cluster, y = mean_relative_abundance, fill = genus_label)
) +
  geom_col(position = position_stack(reverse = TRUE), colour = "grey65", linewidth = 0.2) +
  geom_text(
    aes(label = ifelse(
      mean_relative_abundance >= label_min_proportion,
      scales::percent(mean_relative_abundance, accuracy = 0.1),
      ""
    )),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    show.legend = FALSE
  ) +
  scale_fill_manual(values = genus_colors, drop = FALSE) +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  labs(
    x = "DMM cluster",
    y = "Mean relative abundance (within retained core genera)",
    fill = "Genus",
    title = paste("Top", top_n_genera, "genera per DMM cluster")
  ) +
  theme_bw()

p_top_genera_dmm


# %% [markdown]
# ### DMM cluster composition within LBP tertiles
#
# Each bar represents 100% of samples in one LBP tertile; segments show DMM cluster proportions.
# Segment labels give percentages within each LBP tertile. Samples missing either variable are excluded.
#

# %% 
lbp_dmm_counts <- data.frame(sample_data(ps_core_genus)) |>
  dplyr::filter(!is.na(lbp_tertile), !is.na(dmm_cluster)) |>
  dplyr::count(lbp_tertile, dmm_cluster, name = "n", .drop = FALSE) |>
  dplyr::group_by(lbp_tertile) |>
  dplyr::filter(sum(n) > 0) |>
  dplyr::mutate(proportion = n / sum(n)) |>
  dplyr::ungroup()

p_lbp_dmm <- ggplot(lbp_dmm_counts, aes(x = lbp_tertile, y = proportion, fill = dmm_cluster)) +
  geom_col() +
  geom_text(
    aes(label = ifelse(n > 0, scales::percent(proportion, accuracy = 0.1), "")),
    position = position_stack(vjust = 0.5)
  ) +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  labs(
    x = "LBP tertile",
    y = "Proportion of samples within LBP tertile",
    fill = "DMM cluster",
    title = "DMM cluster composition by LBP tertile"
  ) +
  theme_bw()

p_lbp_dmm


# %% 
