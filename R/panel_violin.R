#'
#' This functions generates violin plots for scGenePanel
#'
#' One violin plot per cell type, split by the metadata group, with pairwise
#' t-tests between the groups.
#'
#' @param panel_df Per-cell data.frame returned by .panel_data()
#' @param cell_type_colname The metadata column name that contains the cell
#'   identity annotations
#' @param cell_type_name The cell type identity to highlight
#' @param meta_group The metadata column name of the variable to split with
#' @param gene Name of gene to explore gene expression
#' @param col_palette Color palettes to choose for violinplot panel. Options are
#'   "tableu" or RColorBrewer qualitative variables like "Dark2", "Paired",
#'   "Set1", "Set2", "Set3", "Accent" etc.
#' @param levels_idents The levels of the metadata column to split with
#'
#' @return patchwork object with one violin plot per cell type
#' @keywords internal
#' @noRd

violin_sig_panel <- function(panel_df,
                          cell_type_colname,
                          cell_type_name,
                          meta_group,
                          gene,
                          col_palette,
                          levels_idents
) {

  # Order of the groups on the x axis: factor levels if the group is a factor, otherwise sorted
  group_levels <- .ordered_levels(panel_df$group)

  # One color per group, named so each group keeps the same color in every cell type
  select_col <- discrete_col_palette(num_colors = length(levels_idents), palette = col_palette)
  select_col <- select_col[seq_along(group_levels)]
  names(select_col) <- group_levels

  # To perform stat tests within groups, we have to actually create the groups
  # and then perform the test within the group, as well as determine max value for
  # each
  loop_idents <- function(x) {

    # Cells of this cell type only, keeping the groups that have cells
    plot_data <- panel_df[panel_df$cell_type == x, ]
    plot_data$group <- factor(as.character(plot_data$group), levels = group_levels)
    plot_data$group <- droplevels(plot_data$group)

    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = group, y = expr, fill = group)) +
      ggplot2::geom_violin(scale = "width", trim = TRUE) +
      ggplot2::scale_fill_manual(values = select_col) +
      ggplot2::theme_classic(base_size = 14) +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                     axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                     legend.position = "none") +
      ggplot2::labs(title = x, x = NULL, y = NULL, fill = meta_group)

    # No expression at all in this cell type: show a 0 to 1 axis instead of a meaningless one around 0
    if (max(plot_data$expr) == 0) {
      p <- p + ggplot2::expand_limits(y = c(0, 1))
    }

    # Get unique values for current object subset
    levels_idents_subset <- levels(plot_data$group)

    group_expression <- split(plot_data$expr, plot_data$group)
    groups_with_variation <- vapply(
      group_expression,
      function(values) {
        length(unique(values[is.finite(values)])) > 1
      },
      logical(1)
    )

    # Pairwise tests require multiple groups with within-group variation.
    # Otherwise ggpubr produces undefined p-value annotations.
    # Display *, **, ***, **** for the Holm-adjusted p-values of the comparisons in this cell type (ns is hidden)
    if (length(levels_idents_subset) > 1 && all(groups_with_variation)) {
      p <- p + ggpubr::geom_pwc(
        ggplot2::aes(group = group),
        method = "t_test",
        p.adjust.method = "holm",
        label = "{p.adj.signif}",
        hide.ns = TRUE,
        na.rm = TRUE,
        # Brackets closer together and closer to the violins than the ggpubr defaults (0.12, 0.05, 0.03)
        step.increase = 0.07,
        bracket.nudge.y = 0.02,
        tip.length = 0.01,
        # Stars sit on their own bracket line, so they don't touch the next bracket above
        vjust = 0.5
      )
    }

    p
  }

  # Order of the cell types: factor levels if the cell type is a factor, otherwise sorted
  cell_types <- .ordered_levels(panel_df$cell_type)
  panels <- lapply(cell_types, loop_idents)

  # transitioned to patchwork since cowplot wasn't aligning x-axis of each plot
  # correctly, due to different heighs of the rotated labels.
  panel_figure <- patchwork::wrap_plots(panels, ncol = length(panels)) +
    patchwork::plot_layout(guides = 'collect', ncol = length(panels))

  return(panel_figure)
}
