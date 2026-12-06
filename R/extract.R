#' Get metadata, gene names and dimension reductions from the input object
#'
#' Works directly on SingleCellExperiment objects. Seurat objects are read
#' with the SeuratObject package, which is only needed for Seurat input.
#'
#' @param object A Seurat or SingleCellExperiment object
#' @return A list with the cell metadata (`meta`), the gene names (`genes`)
#'   and the names of the dimension reductions (`reductions`)
#' @importFrom methods is
#' @noRd

.panel_metadata <- function(object) {

  if (is(object, "SingleCellExperiment")) {
    meta <- as.data.frame(SummarizedExperiment::colData(object))
    genes <- rownames(object)
    reductions <- SingleCellExperiment::reducedDimNames(object)

  } else if (inherits(object, "Seurat")) {
    .check_seuratobject_installed()
    meta <- object[[]]
    genes <- rownames(object)
    reductions <- SeuratObject::Reductions(object)

  } else {
    stop("entered 'object' is not a Seurat or SingleCellExperiment", call. = FALSE)
  }

  obj_info <- list(meta = meta, genes = genes, reductions = reductions)
  return(obj_info)
}


#' Build the per-cell data used by all panels
#'
#' One row per cell, with the expression of the gene, the cell type, the
#' metadata group and the first two dimensions of the dimension reduction.
#'
#' For SingleCellExperiment objects the `logcounts` assay is used. If there is
#' no `logcounts` assay, the `counts` are log-normalized the same way as
#' Seurat's LogNormalize: log1p(counts / library size * 10000).
#'
#' @param object A Seurat or SingleCellExperiment object
#' @param gene Name of gene
#' @param meta_group The metadata column name of the variable to split by
#' @param cell_type_colname The metadata column name that contains the cell
#'   identity annotations
#' @param dim_red Dimension reduction embedding to use
#' @return A data.frame with columns `expr`, `cell_type`, `group`, `dim1` and
#'   `dim2`, and the cell names as row names
#' @noRd

.panel_data <- function(object, gene, meta_group, cell_type_colname, dim_red) {

  if (is(object, "SingleCellExperiment")) {
    meta <- as.data.frame(SummarizedExperiment::colData(object))
    assay_names <- SummarizedExperiment::assayNames(object)

    if ("logcounts" %in% assay_names) {
      expr <- SingleCellExperiment::logcounts(object)[gene, ]
    } else if ("counts" %in% assay_names) {
      message("No 'logcounts' assay found, log-normalizing 'counts' (scale factor 10000)")
      counts <- SingleCellExperiment::counts(object)
      library_size <- Matrix::colSums(counts)
      expr <- log1p(counts[gene, ] / library_size * 10000)
    } else {
      stop("SingleCellExperiment object needs a 'logcounts' or 'counts' assay", call. = FALSE)
    }

    dim_red <- .match_dim_red(dim_red, SingleCellExperiment::reducedDimNames(object))
    embedding <- SingleCellExperiment::reducedDim(object, dim_red)

  } else if (inherits(object, "Seurat")) {
    .check_seuratobject_installed()
    meta <- object[[]]

    # FetchData returns the normalized ("data") values of the default assay
    expr <- SeuratObject::FetchData(object, vars = gene)[, 1]

    dim_red <- .match_dim_red(dim_red, SeuratObject::Reductions(object))
    embedding <- SeuratObject::Embeddings(object, reduction = dim_red)
    embedding <- embedding[colnames(object), , drop = FALSE]

  } else {
    stop("entered 'object' is not a Seurat or SingleCellExperiment", call. = FALSE)
  }

  panel_df <- data.frame(
    expr = as.numeric(expr),
    cell_type = meta[[cell_type_colname]],
    group = meta[[meta_group]],
    dim1 = as.numeric(embedding[, 1]),
    dim2 = as.numeric(embedding[, 2]),
    row.names = colnames(object)
  )

  return(panel_df)
}


#' Find the dimension reduction name, ignoring case
#'
#' So that the default "umap" also finds a reduction called "UMAP".
#'
#' @param dim_red The requested dimension reduction name
#' @param available The dimension reduction names in the object
#' @return The matching name as stored in the object
#' @noRd

.match_dim_red <- function(dim_red, available) {

  if (dim_red %in% available) {
    return(dim_red)
  }

  matched <- available[tolower(available) == tolower(dim_red)]

  if (length(matched) == 0) {
    stop(sprintf("Dimension reduction '%s' not found in the object.\nAvailable reductions: %s",
                 dim_red, paste(available, collapse = ", ")), call. = FALSE)
  }

  return(matched[1])
}


#' Update an old Seurat object to the installed SeuratObject version
#'
#' Seurat objects made with an older version are updated so they work with the
#' installed SeuratObject package.
#'
#' @param object A Seurat object
#' @return The Seurat object, updated if it was made with an older version
#' @importFrom methods slotNames
#' @importFrom utils packageVersion
#' @noRd

.update_seurat_object <- function(object) {

  .check_seuratobject_installed()

  # Check if Seurat object needs version updating
  if ("version" %in% slotNames(object) && !is.null(object@version)) {
    object_version <- package_version(object@version)
    current_version <- packageVersion("SeuratObject")

    # If object version is older than the installed SeuratObject version, update it
    if (object_version < current_version) {
      message("Detected Seurat object version ", object_version,
              " (current: ", current_version, "). Updating object...")

      object <- tryCatch({
        SeuratObject::UpdateSeuratObject(object)
      }, error = function(e) {
        warning("Could not update Seurat object: ", e$message,
                "\nProceeding with original object, but compatibility issues may occur.", call. = FALSE)
        return(object)
      })
    }
  }

  return(object)
}


#' Check that SeuratObject is installed
#'
#' SeuratObject is only needed when the input is a Seurat object.
#'
#' @return returns an error message if SeuratObject is not installed
#' @noRd

.check_seuratobject_installed <- function() {
  if (!requireNamespace("SeuratObject", quietly = TRUE)) {
    stop("The 'SeuratObject' package is needed for Seurat objects. ",
         "Install it with install.packages('SeuratObject')", call. = FALSE)
  }
}


#' Order of the groups or cell types in the plots
#'
#' The factor levels if the column is a factor (only the levels that are used),
#' otherwise sorted alphabetically. The same order is used in every panel.
#'
#' @param values Values of the group or cell type column
#' @return Character vector with the values in plotting order
#' @noRd

.ordered_levels <- function(values) {
  if (is.factor(values)) {
    ordered_values <- levels(droplevels(values))
  } else {
    ordered_values <- sort(unique(as.character(values)))
  }
  return(ordered_values)
}
