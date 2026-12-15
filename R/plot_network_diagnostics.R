#' Plot the distribution of edge weights in a network
#'
#' @param network an edge table with a `Weight` column, e.g. the `network`
#'   element of [run_scion()]'s result. Always pass the full, unthresholded
#'   network here (not an already-filtered one) so `cutoff` is visible in
#'   context against the whole distribution.
#' @param bins number of histogram bins.
#' @param cutoff optional edge-weight cutoff (FDR-based or manual) to mark
#'   with a dashed vertical line. `NULL` (default) or `NA` draws no line.
#' @param title optional plot title -- `NULL` (default) omits it. The
#'   interactive app view skips this (its box header already names the plot);
#'   [save_diagnostic_plots()] and the app's PDF export set one, since an
#'   exported plot has no other title to identify it by.
#' @param label_line if `FALSE` (default), the cutoff line carries its value
#'   as plotly hover text only (via [plotly::ggplotly()]) -- appropriate for
#'   the interactive app. If `TRUE`, also draws the value as permanent on-plot
#'   text, for contexts with no hover available (the static PDF export).
#' @param top_fraction when no `cutoff` is given, the bars are coloured to
#'   highlight the strongest `top_fraction` of edges (default 10%). With a
#'   `cutoff`, they are coloured kept vs. removed instead.
#' @return a `ggplot2` object.
#' @export
plot_weight_distribution <- function(network, bins = 100, cutoff = NULL, title = NULL, label_line = FALSE,
                                     top_fraction = 0.1) {
  has_cutoff <- !is.null(cutoff) && !is.na(cutoff)
  w <- network$Weight
  # Colour splits the edges into two groups so the plot explains itself: with a
  # cutoff, kept vs. removed edges; without one, the strongest edges vs. the rest.
  split_at <- if (has_cutoff) cutoff else unname(stats::quantile(w, 1 - top_fraction, na.rm = TRUE))
  high <- w >= split_at
  labels <- if (has_cutoff) {
    c(sprintf("Kept: weight >= cutoff (%d edges)", sum(high, na.rm = TRUE)),
      sprintf("Removed: below cutoff (%d edges)", sum(!high, na.rm = TRUE)))
  } else {
    c(sprintf("Strongest %g%% of edges (%d, weight >= %s)", 100 * top_fraction, sum(high, na.rm = TRUE),
              signif(split_at, 3)),
      sprintf("Other edges (%d)", sum(!high, na.rm = TRUE)))
  }
  network$group <- factor(ifelse(high, labels[1], labels[2]), levels = labels)

  p <- ggplot2::ggplot(network, ggplot2::aes(x = Weight, fill = group)) +
    # boundary = split_at keeps every bar entirely on one side of the split
    ggplot2::geom_histogram(bins = bins, boundary = split_at, closed = "left", color = "white", linewidth = 0.15) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(scion_colors$highlight, scion_colors$other), labels),
                               drop = FALSE) +
    ggplot2::labs(x = "Edge weight (regulator -> target importance)", y = "Number of edges", fill = NULL,
                  title = title, subtitle = sprintf("%d edges in the network", length(w))) +
    scion_plot_theme() +
    # x = 0 is always in view even when every edge already clears some
    # weightthreshold applied upstream (at inference time) -- otherwise the
    # axis auto-scales tightly to the data and a cutoff drawn right at its
    # lower edge looks like the plot itself starts there, not at 0.
    ggplot2::expand_limits(x = 0)
  if (has_cutoff) {
    cutoff_label <- paste0("Threshold = ", signif(cutoff, 4))
    p <- hover_line(p, "vertical", cutoff, cutoff_label)
    if (isTRUE(label_line)) {
      p <- p + ggplot2::annotate("text", x = cutoff, y = Inf, label = cutoff_label,
                                  hjust = -0.05, vjust = 1.2, color = "red", size = 3, fontface = "bold")
    }
  }
  p
}

#' Compute each regulator's out-degree (number of edges) in a network
#'
#' @param network an edge table with a `Regulator` column.
#' @return a data frame with `Regulator` and `outdegree` columns, one row per
#'   regulator that has at least one edge, sorted by decreasing out-degree.
#' @export
compute_outdegree <- function(network) {
  counts <- table(network$Regulator)
  result <- data.frame(Regulator = names(counts), outdegree = as.integer(counts),
                        stringsAsFactors = FALSE)
  result[order(-result$outdegree), , drop = FALSE]
}

#' Plot the distribution of regulator out-degrees in a network
#'
#' @param network an edge table with a `Regulator` column.
#' @param bins number of histogram bins.
#' @param title optional plot title -- see [plot_weight_distribution()]'s `title` argument.
#' @param top_fraction regulators in this top fraction by out-degree (default
#'   10%) are coloured as hubs.
#' @param n_named how many of the top hubs to name in the subtitle.
#' @return a `ggplot2` object.
#' @export
plot_outdegree_distribution <- function(network, bins = 30, title = NULL, top_fraction = 0.1, n_named = 5) {
  outdegree <- compute_outdegree(network)
  # Hubs: regulators in the top `top_fraction` by number of targets.
  hub_k <- ceiling(unname(stats::quantile(outdegree$outdegree, 1 - top_fraction)))
  is_hub <- outdegree$outdegree >= hub_k
  labels <- c(sprintf("Hub regulators (%d, >= %d targets each)", sum(is_hub), hub_k),
              sprintf("Other regulators (%d)", sum(!is_hub)))
  outdegree$group <- factor(ifelse(is_hub, labels[1], labels[2]), levels = labels)

  top <- utils::head(outdegree, n_named)
  subtitle <- paste(strwrap(paste0("Top hubs (number of targets): ",
                                   paste0(top$Regulator, " (", top$outdegree, ")", collapse = ", ")),
                            width = 85), collapse = "\n")

  # integer counts -> integer bin widths, with an edge just below hub_k so no
  # bar mixes hubs and non-hubs
  binwidth <- max(1, ceiling(diff(range(outdegree$outdegree)) / bins))
  ggplot2::ggplot(outdegree, ggplot2::aes(x = outdegree, fill = group)) +
    ggplot2::geom_histogram(binwidth = binwidth, boundary = hub_k - 0.5, color = "white", linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(scion_colors$highlight, scion_colors$other), labels),
                               drop = FALSE) +
    ggplot2::labs(x = "Out-degree (number of targets a regulator controls)", y = "Number of regulators",
                  fill = NULL, title = title, subtitle = subtitle) +
    scion_plot_theme()
}

# Shared colours / theme for the diagnostic plots: one highlight colour for the
# group the plot is about, a neutral gray for everything else.
scion_colors <- list(highlight = "#257de0", other = "#b8b8b8", second = "#f47230")

scion_plot_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(legend.position = "top", legend.justification = "left",
                   plot.subtitle = ggplot2::element_text(color = "#666666"),
                   panel.grid.minor = ggplot2::element_blank())
}
