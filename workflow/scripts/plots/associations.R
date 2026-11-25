# Association figures use the DESeq2 coefficient per one-SD increase in a predictor.
association_empty_plot <- function(title) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0, y = 0, label = "No associations meet the consensus criterion") +
    ggplot2::labs(title = title) +
    ggplot2::theme_void()
}

association_network <- function(edges, nodes, feature_type = "Genus") {
  if (!nrow(edges)) {
    return(association_empty_plot(paste0(feature_type, "–marker associations")))
  }
  genus <- nodes[nodes$type == feature_type & nodes$degree > 0, ]
  marker <- nodes[nodes$type == "Marker" & nodes$degree > 0, ]
  genus <- genus[order(genus$label), ]
  marker <- marker[order(marker$label), ]
  position <- function(n) if (n == 1) 0.5 else seq(0, 1, length.out = n)
  genus$x <- 0
  marker$x <- 1
  genus$y <- position(nrow(genus))
  marker$y <- position(nrow(marker))
  layout <- rbind(genus, marker)
  edges$y <- genus$y[match(edges$source, genus$id)]
  edges$yend <- marker$y[match(edges$target, marker$id)]
  edges$direction <- ifelse(edges$log2FoldChange > 0, "Positive", "Negative")
  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = 0, xend = 1, y = y, yend = yend, colour = direction, linewidth = abs(log2FoldChange)),
      alpha = 0.55
    ) +
    ggplot2::geom_point(data = layout, ggplot2::aes(x, y, shape = type), size = 2.5) +
    ggplot2::geom_text(data = genus, ggplot2::aes(x = -0.025, y = y, label = label), hjust = 1, size = 3) +
    ggplot2::geom_text(data = marker, ggplot2::aes(x = 1.025, y = y, label = label), hjust = 0, size = 3) +
    ggplot2::scale_colour_manual(values = c(Negative = "#2166ac", Positive = "#b2182b")) +
    ggplot2::scale_linewidth_continuous(range = c(0.3, 1.8), name = "|DESeq2 beta| / SD") +
    ggplot2::scale_x_continuous(limits = c(-0.65, 1.65)) +
    ggplot2::labs(title = paste0(feature_type, "–marker associations"), colour = "Direction", shape = NULL) +
    ggplot2::theme_void() +
    ggplot2::theme(legend.position = "bottom")
}

association_heatmap <- function(pairs, edges, feature_type = "Genus") {
  if (!nrow(edges)) {
    return(association_empty_plot("DESeq2 effects across markers"))
  }
  shown <- pairs[pairs$feature %in% edges$feature, ]
  shown$feature <- factor(shown$feature_label, levels = rev(sort(unique(shown$feature_label))))
  shown$marker_label <- factor(shown$marker_label, levels = unique(pairs$marker_label))
  ggplot2::ggplot(shown, ggplot2::aes(marker_label, feature, fill = log2FoldChange)) +
    ggplot2::geom_tile() +
    ggplot2::geom_point(data = shown[shown$confirmed, ], size = 1.5, colour = "black") +
    ggplot2::scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, na.value = "grey85") +
    ggplot2::labs(
      title = "DESeq2 effects across markers",
      subtitle = paste0(feature_type, " features with at least one confirmed edge; dots mark consensus"),
      x = NULL,
      y = NULL,
      fill = "log2 fold change / SD"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1), panel.grid = ggplot2::element_blank())
}
