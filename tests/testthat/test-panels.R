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
  groups <- as.character(unique(seurat_data$Age))

  umap <- scGenePanel:::umap_panel(
    seurat_data, "CellTypes", "Beta", "Age", "INS", "umap", groups
  )
  expect_true(inherits(umap, "patchwork"))

  panel_df <- scGenePanel:::.panel_data(seurat_data, "INS", "Age", "CellTypes", "umap")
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
  panel_df <- scGenePanel:::.panel_data(seurat_data, "INS", "Age", "CellTypes", "umap")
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
  panel_df <- scGenePanel:::.panel_data(seurat_data, "INS", "Age", "CellTypes", "umap")
  summary <- scGenePanel:::.cellfreq_summary(panel_df, "Beta", "Age")

  expect_named(summary, c(
    "Age", "n_cells", "n_expressing (>0.25)", "% expressed",
    "25%", "50%", "75%", "100%"
  ))

  beta_cells <- seurat_data[, seurat_data$CellTypes == "Beta"]
  expected_counts <- table(beta_cells$Age)
  expect_equal(summary$n_cells, unname(as.integer(expected_counts[summary$Age])))
  expect_true(all(summary$`n_expressing (>0.25)` <= summary$n_cells))
  expect_true(all(summary$`% expressed` >= 0 & summary$`% expressed` <= 100))

  table_grob <- scGenePanel:::cellfreq_panel(panel_df, "Beta", "Age", "INS")
  expect_true(grid::is.grob(table_grob))
})
