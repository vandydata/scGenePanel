#'
#' This functions generates UMAP plots for scGenePanel
#'
#' One UMAP per metadata group, colored by the expression of the gene, with an
#' ellipse around the highlighted cell type. Like scCustomize::FeaturePlot_scCustom:
#' cells without expression are light gray, expressing cells are drawn on top,
#' and the color scale is viridis "plasma" with dark colors for high expression.
#'
#' @param panel_df Per-cell data.frame returned by .panel_data()
#' @param cell_type_colname The metadata column name that contains the cell
#'   identity annotations
#' @param cell_type_name The cell type identity to highlight in UMAP
#' @param meta_group The metadata column name of the variable to split the UMAP,
#'   violinplot and cell frequency table by. for example, to split by disease
#'   condition
#' @param gene Name of gene to explore gene expression
#' @param dim_red Dimension reduction embedding used, for the axis labels
#' @param levels_idents The levels of the metadata column to split with
#' @param group_order User defined order of the meta_groups to be displayed
#'
#' @return patchwork object with one UMAP plot per group
#' @keywords internal
#' @noRd

umap_panel <- function(panel_df,
                       cell_type_colname,
                       cell_type_name,
                       meta_group,
                       gene,
                       dim_red,
                       levels_idents,
                       group_order = NULL) {

  # Same color scale in every group panel, from 0 to the highest expression value
  max_expression <- max(panel_df$expr)
  if (max_expression > 0) {
    color_limits <- c(0, max_expression)
  } else {
    color_limits <- NULL
  }

  # Same axis limits in every group panel, from all cells, so the clusters are in the same place in every panel.
  # 15% extra space on each side so the ellipse around the highlighted cell type is not cut off.
  x_range <- range(panel_df$dim1)
  y_range <- range(panel_df$dim2)
  x_margin <- (x_range[2] - x_range[1]) * 0.15
  y_margin <- (y_range[2] - y_range[1]) * 0.15
  x_limits <- c(x_range[1] - x_margin, x_range[2] + x_margin)
  y_limits <- c(y_range[1] - y_margin, y_range[2] + y_margin)

  # Axis labels, e.g. UMAP_1 and UMAP_2
  x_label <- paste0(toupper(dim_red), "_1")
  y_label <- paste0(toupper(dim_red), "_2")

  # loop through group idents for respective umaps
  loop_idents <- function(x) {

    # Cells of this group only, sorted so the expressing cells are drawn on top
    plot_data <- panel_df[as.character(panel_df$group) == x, ]
    plot_data <- plot_data[order(plot_data$expr), ]

    # Cells without expression are drawn in light gray (the NA color)
    plot_data$expr[plot_data$expr <= 0] <- NA

    # Cells of the highlighted cell type, for the ellipse
    highlight_data <- plot_data[plot_data$cell_type == cell_type_name, ]
    highlight_data$cell_type <- factor(as.character(highlight_data$cell_type), levels = cell_type_name)

    plot1 <- ggplot2::ggplot(plot_data, ggplot2::aes(x = dim1, y = dim2)) +
      ggplot2::geom_point(ggplot2::aes(colour = expr), size = 1, alpha = 0.5) +
      ggforce::geom_mark_ellipse(data = highlight_data,
                                 ggplot2::aes(x = dim1, y = dim2, fill = cell_type),
                                 alpha = 0.1) +
      ggplot2::scale_colour_viridis_c(option = "plasma", direction = -1,
                                      limits = color_limits, na.value = "lightgray") +
      ggplot2::coord_cartesian(xlim = x_limits, ylim = y_limits) +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                     aspect.ratio = 1,
                     legend.key.height = ggplot2::unit(1.5, "lines"),
                     legend.key.width = ggplot2::unit(0.8, "lines"),
                     legend.title = ggplot2::element_text(size = 12),
                     legend.text = ggplot2::element_text(size = 10)) +
      ggplot2::labs(title = x, x = x_label, y = y_label, colour = "Expression") +
      # No legend for the ellipse: it is always the one highlighted cell type, explained in the figure caption
      ggplot2::guides(fill = "none")

    plot1
  }

  # Generate panels
  if (!is.null(group_order)) {
    levels_idents <- levels_idents[order(match(levels_idents, group_order))]
  }

  panels <- lapply(levels_idents, loop_idents)

  # Remove legend from all panels except the last one.
  # Each panel is wrapped on its own so the panels are spread evenly over the full width.
  for (i in seq_along(panels)) {
    if(i != length(levels_idents)){
      panels[[i]] <- panels[[i]] + ggplot2::theme(legend.position = "none")
    }
    panels[[i]] <- patchwork::wrap_plots(panels[[i]])
  }

  panel_figure <- patchwork::wrap_plots(panels, ncol = length(panels))

  return(panel_figure)

}
