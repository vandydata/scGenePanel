# TRUE if the app returned its red "Error: ..." plot instead of a figure
is_error_plot <- function(p) {
  inherits(p, "ggplot") && length(p$layers) == 1 && grepl("^Error:", p$layers[[1]]$aes_params$label %||% "")
}

test_that("Shiny UI and server work with SingleCellExperiment input", {
  ui <- scGenePanel:::create_genepanel_ui(sce_data)
  expect_s3_class(ui, "shiny.tag")

  server <- scGenePanel:::create_genepanel_server(sce_data)
  expect_true(is.function(server))

  shiny::testServer(server, {
    session$setInputs(Gene = "INS", cell_type_colname = "CellTypes", meta_group = "Age",
                      dim_red = "umap", color = "Tableau")
    session$setInputs(cell_type_name = "Beta")

    expect_true(inputs_valid())

    full_figure <- suppressMessages(generate_full_figure())
    expect_s3_class(full_figure, "ggplot")
    expect_false(is_error_plot(full_figure))

    expect_true(inherits(suppressMessages(generate_umap_plot()), "patchwork"))
    expect_true(inherits(suppressMessages(generate_violin_plot()), "patchwork"))

    table_plot <- suppressMessages(generate_table_plot())
    expect_s3_class(table_plot, "ggplot")
    expect_false(is_error_plot(table_plot))
  })
})

test_that("Shiny plots show the error message when a plot can't be made", {
  server <- scGenePanel:::create_genepanel_server(sce_data)

  shiny::testServer(server, {
    # The dimension reduction doesn't exist
    session$setInputs(Gene = "INS", cell_type_colname = "CellTypes", meta_group = "Age",
                      dim_red = "tsne", color = "Tableau")
    session$setInputs(cell_type_name = "Beta")

    expect_true(is_error_plot(suppressMessages(generate_full_figure())))
    expect_true(is_error_plot(suppressMessages(generate_umap_plot())))
  })
})

test_that("Shiny UI and server work with Seurat input", {
  skip_if_not_installed("SeuratObject")

  ui <- scGenePanel:::create_genepanel_ui(seurat_data)
  expect_s3_class(ui, "shiny.tag")

  server <- scGenePanel:::create_genepanel_server(seurat_data)
  shiny::testServer(server, {
    session$setInputs(Gene = "INS", cell_type_colname = "CellTypes", meta_group = "Age",
                      dim_red = "umap", color = "Tableau")
    session$setInputs(cell_type_name = "Beta")

    full_figure <- suppressMessages(generate_full_figure())
    expect_s3_class(full_figure, "ggplot")
    expect_false(is_error_plot(full_figure))
  })
})

test_that("default cell type column prefers 'cell', then 'cluster' columns", {
  expect_equal(scGenePanel:::.ui_default_celltype_col(c("Age", "CellTypes", "seurat_clusters")), "CellTypes")
  expect_equal(scGenePanel:::.ui_default_celltype_col(c("Age", "seurat_clusters", "Sex")), "seurat_clusters")
  expect_equal(scGenePanel:::.ui_default_celltype_col(c("Age", "Sex")), "Age")
})

test_that("downloaded plots are saved as PNG and PDF", {
  plot <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) + ggplot2::geom_point()

  png_file <- tempfile(fileext = ".png")
  scGenePanel:::.save_plot(png_file, plot, "png", width = 4, height = 3)
  expect_true(file.exists(png_file))

  skip_if_not(capabilities("cairo"), "cairo_pdf is not available")
  pdf_file <- tempfile(fileext = ".pdf")
  scGenePanel:::.save_plot(pdf_file, plot, "pdf", width = 4, height = 3)
  expect_true(file.exists(pdf_file))
})

test_that("old Seurat objects are updated to the installed SeuratObject version", {
  skip_if_not_installed("SeuratObject")

  # Pretend the bundled Seurat example was made with an older version
  old_object <- readRDS(system.file("extdata", "Shrestha_jci2021.500cells-seurat.Rds", package = "scGenePanel"))
  old_object@version <- package_version("4.0.0")

  updated <- suppressMessages(suppressWarnings(scGenePanel:::.update_seurat_object(old_object)))
  expect_equal(package_version(updated@version), packageVersion("SeuratObject"))
})
