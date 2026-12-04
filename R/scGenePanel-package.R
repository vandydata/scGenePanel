#' scGenePanel: Multi-panel Gene Expression Visualization for Single-Cell Data
#'
#' Create comprehensive multi-panel visualizations for single-cell RNA-seq data,
#' focusing on specific genes across cell types and experimental conditions.
#' The package generates integrated plots showing UMAP projections, violin plots,
#' and summary tables in a single publication-ready figure.
#'
#' @section Main Functions:
#' \itemize{
#'   \item \code{\link{scGenePanel}}: Main function for creating multi-panel gene visualizations
#'   \item \code{\link{scGenePanelShiny}}: Interactive Shiny application for exploring data
#' }
#'
#' @section Key Features:
#' \itemize{
#'   \item UMAP plots with highlighted cell types
#'   \item Violin plots showing gene expression distributions
#'   \item Cell frequency tables and statistics
#'   \item Support for both Seurat and SingleCellExperiment objects
#'   \item Customizable color palettes and grouping orders
#'   \item Publication-ready output
#' }
#'
#' @section Getting Started:
#' See \code{\link{scGenePanel}} for detailed usage examples.
#'
#' @return This is package documentation and does not return a value.
#' @keywords internal
#' @name scGenePanel-package
#' @aliases scGenePanel-package
"_PACKAGE"

utils::globalVariables(c("expr", "group", "cell_type", "dim1", "dim2"))
