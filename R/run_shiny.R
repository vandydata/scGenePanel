
#' Launch Interactive Gene Panel Shiny Application
#'
#' `scGenePanelShiny` launches a Shiny web application for interactive
#' exploration of single-cell gene expression data with dynamic parameter
#' selection.
#'
#' @param object A SingleCellExperiment or Seurat object. If NULL, loads the example data
#' @return A Shiny app object. At the console, the app opens in the browser.
#' @examples
#' # Example 1: Launch with example data
#' if (interactive()){
#'   scGenePanelShiny()
#' }
#'
#' # Example 2: Launch with SCE object
#' sce_file <- system.file("extdata", "Shrestha_jci2021.500cells-sce.Rds", package = "scGenePanel")
#' data <- readRDS(sce_file)
#' if (interactive()){
#'   scGenePanelShiny(data)
#' }
#'
#' # Example 3: Launch with Seurat object (needs the SeuratObject package)
#' if (interactive() && requireNamespace("SeuratObject", quietly = TRUE)){
#'   seurat_file <- system.file("extdata", "Shrestha_jci2021.500cells-seurat.Rds",
#'                              package = "scGenePanel")
#'   data <- readRDS(seurat_file)
#'   scGenePanelShiny(data)
#' }
#'
#' @export

scGenePanelShiny <- function(object = NULL) {

  # Capture the filename of the object
  object_name <- deparse(substitute(object))

  # Load/prepare data
  if (!is.null(object)) {
    # Validate the object
    if (!inherits(object, c("Seurat", "SingleCellExperiment"))) {
      stop("object must be a Seurat or SingleCellExperiment object")
    }
    data <- object

    # Seurat objects made with an older version are updated first
    if (inherits(data, "Seurat")) {
      data <- .update_seurat_object(data)
    }

    # Store the object name for use in the app
    attr(data, "object_name") <- object_name
    message(sprintf("Using provided data object: %s", object_name))
  } else {
    # Load example data (SingleCellExperiment, so it works without SeuratObject)
    data <- readRDS(system.file("extdata", "Shrestha_jci2021.500cells-sce.Rds", package = "scGenePanel"))
    attr(data, "object_name") <- "test_data"
    message("Using example pancreatic islet data")
  }

  # Images used by the app (logo, example figure) from the installed package's www folder
  shiny::addResourcePath("scGenePanel-www", system.file("www", package = "scGenePanel"))

  # Create UI and server
  ui <- create_genepanel_ui(data)
  server <- create_genepanel_server(data)

  # Launch the app
  shiny::shinyApp(ui = ui, server = server, options = list(launch.browser = TRUE))
}
