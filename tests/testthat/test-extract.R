test_that("panel data has one row per cell with the expected columns", {
  panel_df <- scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap")

  expect_named(panel_df, c("expr", "cell_type", "group", "dim1", "dim2"))
  expect_equal(nrow(panel_df), ncol(sce_data))
  expect_equal(rownames(panel_df), colnames(sce_data))
  expect_equal(panel_df$cell_type, sce_data$CellTypes)
  expect_equal(panel_df$group, sce_data$Age)
})

test_that("SCE without logcounts is log-normalized like Seurat", {
  # Remove the logcounts assay of the example, so only the counts are left
  sce_counts_only <- sce_data
  SummarizedExperiment::assay(sce_counts_only, "logcounts") <- NULL

  expect_message(
    panel_df <- scGenePanel:::.panel_data(sce_counts_only, "INS", "Age", "CellTypes", "umap"),
    "No 'logcounts' assay found"
  )

  counts <- SingleCellExperiment::counts(sce_counts_only)
  expected <- log1p(counts["INS", ] / Matrix::colSums(counts) * 10000)
  expect_equal(panel_df$expr, as.numeric(expected))

  # Values are on the log scale, not raw counts
  expect_lt(max(panel_df$expr), 20)
})

test_that("SCE logcounts are used when present", {
  sce_log <- sce_data
  SingleCellExperiment::logcounts(sce_log) <- SingleCellExperiment::counts(sce_log) * 0 + 1

  panel_df <- scGenePanel:::.panel_data(sce_log, "INS", "Age", "CellTypes", "umap")
  expect_true(all(panel_df$expr == 1))
})

test_that("SCE and Seurat inputs give the same cell-frequency table", {
  skip_if_not_installed("SeuratObject")

  sce_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  seurat_df <- scGenePanel:::.panel_data(seurat_data, "INS", "Age", "CellTypes", "umap")

  sce_summary <- scGenePanel:::.cellfreq_summary(sce_df, "Beta", "Age")
  seurat_summary <- scGenePanel:::.cellfreq_summary(seurat_df, "Beta", "Age")

  expect_equal(sce_summary, seurat_summary)
})

test_that("dimension reduction names are matched ignoring case", {
  expect_equal(scGenePanel:::.match_dim_red("umap", c("pca", "UMAP")), "UMAP")
  expect_equal(scGenePanel:::.match_dim_red("UMAP", c("pca", "umap")), "umap")
  expect_error(scGenePanel:::.match_dim_red("tsne", c("pca", "umap")), "not found")
})

test_that("cells with NA cell type or group are removed", {
  panel_df <- suppressMessages(scGenePanel:::.panel_data(sce_data, "INS", "Age", "CellTypes", "umap"))
  panel_df$cell_type[1] <- NA
  panel_df$group[2] <- NA

  cleaned <- suppressMessages(scGenePanel:::.validate_and_clean_nas(panel_df, "CellTypes", "Age"))
  expect_equal(nrow(cleaned), nrow(panel_df) - 2)
})
