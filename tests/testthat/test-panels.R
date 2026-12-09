test_that("discrete palettes provide usable colors and warn on fallbacks", {
  for (palette in c("Set1", "Set2", "Set3", "Dark2", "Paired")) {
    colors <- discrete_col_palette(num_colors = 3, palette = palette)
    expect_gte(length(colors), 3)
    expect_true(all(grepl("^#", colors)))
  }

  expect_warning(
    colors <- discrete_col_palette(num_colors = 3, palette = "not-a-palette"),
    "unknown palette"
  )
  expect_equal(length(colors), 3)
})

test_that("plot panels expose the expected plot structure", {
  groups <- as.character(unique(sce_data$Age))

  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))

  umap <- scGenePanel:::umap_panel(
    panel_df, "CellTypes", "Beta", "Age", "INS", "umap", groups
  )
  expect_true(inherits(umap, "patchwork"))
  expect_length(umap, length(groups))
  violin_sig <- scGenePanel:::violin_sig_panel(
    panel_df, "CellTypes", "Beta", "Age", "INS", "Dark2", groups
  )
  expect_true(inherits(violin_sig, "patchwork"))

  # One violin plot per cell type, titled with the cell type
  expect_length(violin_sig, length(unique(panel_df$cell_type)))
  first_violin <- violin_sig[[1]]
  expect_true(any(vapply(
    first_violin$layers,
    function(layer) inherits(layer$geom, "GeomViolin"),
    logical(1)
  )))
  expect_equal(first_violin$labels$title, as.character(unique(panel_df$cell_type))[1])
})

test_that("violin colors are the same for a group in every cell type", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))

  # Remove one group from the first cell type, so the cell types have different groups
  first_type <- as.character(panel_df$cell_type[1])
  panel_df <- panel_df[!(panel_df$cell_type == first_type & panel_df$group == "14y"), ]

  violin_sig <- scGenePanel:::violin_sig_panel(
    panel_df, "CellTypes", "Beta", "Age", "INS", "Dark2", groups
  )

  # Colors actually drawn for each group, per cell type
  colors_by_group <- list()
  for (i in seq_along(violin_sig)) {
    built <- ggplot2::ggplot_build(violin_sig[[i]])
    plot_groups <- levels(violin_sig[[i]]$data$group)
    plot_fills <- unique(built$data[[1]][, c("x", "fill")])
    for (j in seq_len(nrow(plot_fills))) {
      group_name <- plot_groups[plot_fills$x[j]]
      colors_by_group[[group_name]] <- c(colors_by_group[[group_name]], plot_fills$fill[j])
    }
  }

  for (group_name in names(colors_by_group)) {
    expect_length(unique(colors_by_group[[group_name]]), 1)
  }
})

test_that("cell-frequency summary values and renderer agree", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  summary <- scGenePanel:::.cellfreq_summary(panel_df, "Beta", "Age")

  expect_named(summary, c(
    "Age", "n_cells", "n_expressing (>0.25)", "% expressed",
    "25%", "50%", "75%", "100%"
  ))

  beta_cells <- sce_data[, sce_data$CellTypes == "Beta"]
  expected_counts <- table(beta_cells$Age)
  expect_equal(summary$n_cells, unname(as.integer(expected_counts[summary$Age])))
  expect_true(all(summary$`n_expressing (>0.25)` <= summary$n_cells))
  expect_true(all(summary$`% expressed` >= 0 & summary$`% expressed` <= 100))

  table_grob <- scGenePanel:::cellfreq_panel(panel_df, "Beta", "Age", "INS")
  expect_true(grid::is.grob(table_grob))
})

test_that("UMAP panels share one color scale and follow group_order", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))
  group_order <- sort(groups, decreasing = TRUE)

  umap <- scGenePanel:::umap_panel(
    panel_df, "CellTypes", "Beta", "Age", "INS", "umap", groups, group_order
  )

  # Panels follow group_order
  titles <- vapply(seq_along(umap), function(i) umap[[i]][[1]]$labels$title, character(1))
  expect_equal(titles, group_order)

  # Every panel uses the same color limits, from 0 to the highest expression
  expected_limits <- c(0, max(panel_df$expr))
  for (i in seq_along(umap)) {
    color_scale <- umap[[i]][[1]]$scales$get_scales("colour")
    expect_equal(color_scale$limits, expected_limits)
  }

  # Cells without expression are NA (light gray) and drawn first, under the expressing cells
  first_panel_data <- umap[[1]][[1]]$data
  expect_true(all(is.na(first_panel_data$expr) | first_panel_data$expr > 0))
  n_na <- sum(is.na(first_panel_data$expr))
  if (n_na > 0) {
    expect_true(all(is.na(first_panel_data$expr[seq_len(n_na)])))
  }
})

test_that("the cell-frequency table does not change the user's flextable defaults", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))

  defaults_before <- flextable::get_flextable_defaults()
  table_grob <- scGenePanel:::cellfreq_panel(panel_df, "Beta", "Age", "INS")
  defaults_after <- flextable::get_flextable_defaults()

  expect_equal(defaults_after, defaults_before)
})

test_that("violin stars use the Holm-adjusted p-values", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))
  violin_sig <- scGenePanel:::violin_sig_panel(
    panel_df, "CellTypes", "Beta", "Age", "INS", "Dark2", groups
  )

  for (i in seq_along(violin_sig)) {
    built <- ggplot2::ggplot_build(violin_sig[[i]])
    if (length(built$data) >= 2 && "p.adj.signif" %in% names(built$data[[2]])) {
      pwc_data <- built$data[[2]]
      expect_equal(pwc_data$label, pwc_data$p.adj.signif)
    }
  }
})

test_that("UMAP panels share the same axis limits", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))
  umap <- scGenePanel:::umap_panel(panel_df, "CellTypes", "Beta", "Age", "INS", "umap", groups)

  x_limits <- lapply(seq_along(umap), function(i) umap[[i]][[1]]$coordinates$limits$x)
  y_limits <- lapply(seq_along(umap), function(i) umap[[i]][[1]]$coordinates$limits$y)
  for (i in seq_along(umap)) {
    expect_equal(x_limits[[i]], x_limits[[1]])
    expect_equal(y_limits[[i]], y_limits[[1]])
  }

  # The limits include every cell, with some extra space
  expect_lt(x_limits[[1]][1], min(panel_df$dim1))
  expect_gt(x_limits[[1]][2], max(panel_df$dim1))
})

test_that("UMAP has a colour legend for expression and no cell type legend", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))
  umap <- scGenePanel:::umap_panel(panel_df, "CellTypes", "Beta", "Age", "INS", "umap", groups)

  # The last panel keeps the legend
  last_panel <- umap[[length(umap)]][[1]]
  expect_null(ggplot2::get_guide_data(last_panel, "fill"))
  expect_false(is.null(ggplot2::get_guide_data(last_panel, "colour")))
})

test_that("significance brackets use the tighter spacing", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))
  violin_sig <- scGenePanel:::violin_sig_panel(panel_df, "CellTypes", "Beta", "Age", "INS", "Dark2", groups)

  found_brackets <- FALSE
  for (i in seq_along(violin_sig)) {
    for (layer in violin_sig[[i]]$layers) {
      if (!is.null(layer$stat_params$step.increase)) {
        found_brackets <- TRUE
        expect_equal(layer$stat_params$step.increase, 0.07)
        expect_equal(layer$stat_params$bracket.nudge.y, 0.02)
        expect_equal(layer$stat_params$tip.length, 0.01)
        expect_equal(layer$aes_params$vjust, 0.5)
      }
    }
  }
  expect_true(found_brackets)
})

test_that("the full figure is assembled with row labels and a caption", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  groups <- as.character(unique(panel_df$group))
  umap <- scGenePanel:::umap_panel(panel_df, "CellTypes", "Beta", "Age", "INS", "umap", groups)
  violin <- scGenePanel:::violin_sig_panel(panel_df, "CellTypes", "Beta", "Age", "INS", "Dark2", groups)
  table_grob <- scGenePanel:::cellfreq_panel(panel_df, "Beta", "Age", "INS")

  figure <- scGenePanel:::.assemble_panel(umap, violin, table_grob,
                                          gene = "INS", cell_type_name = "Beta", meta_group = "Age")
  expect_s3_class(figure, "ggplot")

  # The figure can be drawn
  output_file <- tempfile(fileext = ".png")
  ggplot2::ggsave(output_file, figure, width = 12, height = 7, dpi = 30)
  expect_true(file.exists(output_file))
})

test_that("figure size depends on the number of panels side by side", {
  # Few panels: minimum width
  expect_equal(scGenePanel:::.panel_size(n_groups = 3, n_cell_types = 3), list(width = 12, height = 12))

  # Many panels: maximum width
  expect_equal(scGenePanel:::.panel_size(n_groups = 5, n_cell_types = 9), list(width = 24, height = 15))

  # In between: about 2.5 inches per panel, from the widest row
  expect_equal(scGenePanel:::.panel_size(n_groups = 2, n_cell_types = 6), list(width = 17, height = 13.25))
})
