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
    expect_s3_class(suppressMessages(generate_full_figure()), "ggplot")
    expect_true(inherits(suppressMessages(generate_umap_plot()), "patchwork"))
    expect_true(inherits(suppressMessages(generate_violin_plot()), "patchwork"))
    expect_s3_class(suppressMessages(generate_table_plot()), "ggplot")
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

    expect_s3_class(suppressMessages(generate_full_figure()), "ggplot")
  })
})

test_that("default cell type column prefers 'cell', then 'cluster' columns", {
  expect_equal(scGenePanel:::.ui_default_celltype_col(c("Age", "CellTypes", "seurat_clusters")), "CellTypes")
  expect_equal(scGenePanel:::.ui_default_celltype_col(c("Age", "seurat_clusters", "Sex")), "seurat_clusters")
  expect_equal(scGenePanel:::.ui_default_celltype_col(c("Age", "Sex")), "Age")
})

test_that("old Seurat objects are updated to the installed SeuratObject version", {
  skip_if_not_installed("SeuratObject")

  # Pretend the bundled Seurat example was made with an older version
  old_object <- readRDS(system.file("extdata", "Shrestha_jci2021.500cells-seurat.Rds", package = "scGenePanel"))
  old_object@version <- package_version("4.0.0")

  updated <- suppressMessages(suppressWarnings(scGenePanel:::.update_seurat_object(old_object)))
  expect_equal(package_version(updated@version), packageVersion("SeuratObject"))
})
