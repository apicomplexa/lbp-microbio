#' Mean sample relative abundance of the top classified genera in each DMM cluster.
plot_dmm_genera <- function(phy, assignments, cluster_col, top_n = 10L) {
  meta <- data.frame(phyloseq::sample_data(phy))
  meta$dmm_cluster <- assignments[[cluster_col]][match(rownames(meta), assignments$sample_id)]
  stopifnot(!anyNA(meta$dmm_cluster))
  phyloseq::sample_data(phy) <- phyloseq::sample_data(meta)
  rel <- phyloseq::transform_sample_counts(phy, function(x) x / sum(x))
  abundance <- phyloseq::psmelt(rel) |>
    dplyr::mutate(
      genus_label = dplyr::if_else(
        is.na(genus) | trimws(as.character(genus)) == "",
        "Unclassified",
        as.character(genus)
      )
    ) |>
    dplyr::group_by(Sample, dmm_cluster, genus_label) |>
    dplyr::summarise(relative_abundance = sum(Abundance), .groups = "drop") |>
    dplyr::group_by(dmm_cluster, genus_label) |>
    dplyr::summarise(mean_relative_abundance = mean(relative_abundance), .groups = "drop")
  top <- abundance |>
    dplyr::filter(!grepl("^unclassified", trimws(genus_label), ignore.case = TRUE)) |>
    dplyr::group_by(dmm_cluster) |>
    dplyr::slice_max(mean_relative_abundance, n = top_n, with_ties = FALSE) |>
    dplyr::ungroup()
  other <- abundance |>
    dplyr::anti_join(top, by = c("dmm_cluster", "genus_label")) |>
    dplyr::group_by(dmm_cluster) |>
    dplyr::summarise(mean_relative_abundance = sum(mean_relative_abundance), .groups = "drop") |>
    dplyr::mutate(genus_label = "Other genera")
  genera <- unique(top$genus_label)
  colors <- c(setNames(hcl.colors(length(genera), "Dark 3"), genera), "Other genera" = "white")
  dat <- dplyr::bind_rows(top, other) |>
    dplyr::mutate(genus_label = factor(genus_label, levels = c(genera, "Other genera")))
  ggplot(dat, aes(dmm_cluster, mean_relative_abundance, fill = genus_label)) +
    geom_col(position = position_stack(reverse = TRUE), colour = "grey65", linewidth = 0.2) +
    geom_text(
      aes(
        label = ifelse(mean_relative_abundance >= 0.05, scales::percent(mean_relative_abundance, accuracy = 0.1), "")
      ),
      position = position_stack(vjust = 0.5, reverse = TRUE),
      size = 3
    ) +
    scale_fill_manual(values = colors, drop = FALSE) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    labs(x = "DMM cluster", y = "Mean relative abundance (retained core genera)", fill = "Genus") +
    theme_bw() +
    theme(legend.position = "bottom") +
    guides(fill = guide_legend(ncol = 3))
}

#' Cluster proportions within each LBP phenotype, with counts and percentages.
plot_dmm_lbp <- function(assignments, cluster_col, group_col, group_title) {
  dat <- assignments |>
    dplyr::transmute(lbp_group = .data[[group_col]], dmm_cluster = .data[[cluster_col]]) |>
    dplyr::filter(!is.na(lbp_group), !is.na(dmm_cluster)) |>
    dplyr::count(lbp_group, dmm_cluster, name = "n", .drop = FALSE) |>
    dplyr::group_by(lbp_group) |>
    dplyr::filter(sum(n) > 0) |>
    dplyr::mutate(proportion = n / sum(n)) |>
    dplyr::ungroup()
  levels <- levels(dat$dmm_cluster)
  colors <- setNames(hcl.colors(length(levels), "Dark 3"), levels)
  ggplot(dat, aes(lbp_group, proportion, fill = dmm_cluster)) +
    geom_col() +
    geom_text(
      aes(label = ifelse(n > 0, paste0(scales::percent(proportion, accuracy = 0.1), "\n(n = ", n, ")"), "")),
      position = position_stack(vjust = 0.5),
      size = 3
    ) +
    scale_fill_manual(values = colors) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    labs(x = group_title, y = "Proportion of samples within LBP group", fill = "DMM cluster") +
    theme_bw() +
    theme(legend.position = "bottom")
}
