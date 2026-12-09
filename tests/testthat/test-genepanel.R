test_that("scGenePanel works with valid Seurat input and writes to output_dir", {
  skip_if_not_installed("SeuratObject")

  output_dir <- tempfile("scGenePanel-test-")
  dir.create(output_dir)

  result <- scGenePanel(
    object = seurat_data,
    gene = "INS",
    meta_group = "Age",
    cell_type_name = "Beta",
    cell_type_colname = "CellTypes",
    col_palette = "Dark2",
    group_order = c("14y", "39y", "66y"),
    output_dir = output_dir
  )

  expect_s3_class(result, "ggplot")
  expect_true(file.exists(file.path(
    output_dir, "scGenePanel__INS_Beta_Age_umap.png"
  )))
  expect_true(file.exists(file.path(
    output_dir, "scGenePanel__INS_Beta_Age_umap.pdf"
  )))
})

test_that("scGenePanel works with SingleCellExperiment input", {
  output_dir <- tempfile("scGenePanel-test-")
  dir.create(output_dir)

  result <- scGenePanel(
    object = sce_data,
    gene = "INS",
    meta_group = "Age",
    cell_type_name = "Beta",
    cell_type_colname = "CellTypes",
    output_dir = output_dir
  )

  expect_s3_class(result, "ggplot")
})

test_that("scGenePanel validates inputs", {
  expect_error(
    scGenePanel(sce_data, "NONEXISTENT_GENE", "Age", "Beta", "CellTypes"),
    "not found"
  )
  expect_error(
    scGenePanel(sce_data, "INS", "Age", "Beta", "INVALID_COLUMN"),
    "Cell type column.*not found in metadata"
  )
  expect_error(
    scGenePanel(sce_data, "INS", "Age", "INVALID_CELL_TYPE", "CellTypes"),
    "Cell type.*not found in column"
  )
  expect_error(
    scGenePanel(sce_data, "INS", "INVALID_GROUP", "Beta", "CellTypes"),
    "Metadata group.*not found in object metadata"
  )
  expect_error(
    scGenePanel(data.frame(x = 1:10, y = 1:10), "INS", "Age", "Beta", "CellTypes"),
    "not a Seurat or SingleCellExperiment"
  )
  expect_error(scGenePanel(sce_data), "argument.*missing")
})

test_that("small-group warning ignores cell types removed by subsetting", {
  # Keep 3 cell types but not their factor levels, as after subset() without droplevels()
  sce_subset <- sce_data[, sce_data$CellTypes %in% c("Alpha", "Beta", "Delta")]
  obj_info <- scGenePanel:::.panel_metadata(sce_subset)

  # Delta has fewer than 3 cells in some ages, but removed cell types such as Gamma are not reported
  expect_warning(scGenePanel:::.check_cell_counts(obj_info, "Age", "CellTypes"), "Delta in 14y")
  warning_message <- tryCatch(scGenePanel:::.check_cell_counts(obj_info, "Age", "CellTypes"),
                              warning = function(w) conditionMessage(w))
  expect_false(grepl("Gamma", warning_message))
})

test_that("scGenePanel only saves files when output_dir is given", {
  # Default output_dir = NULL: the plot is returned and no file is written
  files_before <- list.files(tempdir(), pattern = "^scGenePanel__", recursive = TRUE)
  result <- suppressMessages(suppressWarnings(scGenePanel(
    object = sce_data,
    gene = "INS",
    meta_group = "Age",
    cell_type_name = "Beta",
    cell_type_colname = "CellTypes"
  )))
  files_after <- list.files(tempdir(), pattern = "^scGenePanel__", recursive = TRUE)

  expect_s3_class(result, "ggplot")
  expect_equal(files_after, files_before)

  # With output_dir, a PNG and a PDF are written there
  output_dir <- tempfile("scGenePanel-test-")
  dir.create(output_dir)
  suppressMessages(suppressWarnings(scGenePanel(sce_data, "INS", "Age", "Beta", "CellTypes",
                                                output_dir = output_dir)))
  expect_setequal(list.files(output_dir), c("scGenePanel__INS_Beta_Age_umap.png",
                                            "scGenePanel__INS_Beta_Age_umap.pdf"))

  # A directory that does not exist gives a clear error
  expect_error(
    suppressMessages(suppressWarnings(scGenePanel(sce_data, "INS", "Age", "Beta", "CellTypes",
                                                  output_dir = file.path(tempdir(), "does-not-exist")))),
    "output_dir.*does not exist"
  )
})
