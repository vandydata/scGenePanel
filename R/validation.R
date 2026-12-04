#' Check and Convert Seurat Object with Automatic Version Updating
#'
#' Convert SingleCellExperiment object to Seurat object and automatically
#' update Seurat objects to current package version for compatibility
#'
#' @param object A Seurat or SingleCellExperiment object
#' @return returns an error message if the object is not among the expected
#'   input object types, or a properly versioned Seurat object
#' @importFrom methods is
#' @importFrom methods slotNames
#' @importFrom utils packageVersion combn
#' @importFrom Seurat UpdateSeuratObject
#' @importFrom SummarizedExperiment assayNames
#' @noRd

.make_seurat <- function(object) {

  # Handle Seurat objects
  if (inherits(object, "Seurat")) {
    # Check if Seurat object needs version updating
    if ("version" %in% slotNames(object) && !is.null(object@version)) {
      object_version <- package_version(object@version)
      current_version <- packageVersion("Seurat")

      # If object version is older than current Seurat version, update it
      if (object_version < current_version) {
        message("Detected Seurat object version ", object_version,
                " (current: ", current_version, "). Updating object...")

        # Check if UpdateSeuratObject function exists
        if (exists("UpdateSeuratObject", where = asNamespace("Seurat"))) {
          tryCatch({
            object <- UpdateSeuratObject(object)
            message("Successfully updated Seurat object to version ", object@version)
          }, error = function(e) {
            warning("Could not update Seurat object: ", e$message,
                   "\nProceeding with original object, but compatibility issues may occur.")
          })
        } else {
          warning("UpdateSeuratObject function not available. ",
                 "Please update your Seurat installation.")
        }
      }
    }
    return(object)

  } else if (is(object, "SingleCellExperiment")) {
    # Check if the count assay exists
    if (dim(SingleCellExperiment::counts(object))[1] == 0 || dim(SingleCellExperiment::counts(object))[2] == 0) {
      stop("counts assay is empty", call. = FALSE)
    }

    # Convert SingleCellExperiment object to Seurat object, using logcounts if it exists,
    # otherwise log-normalize the counts
    if ("logcounts" %in% SummarizedExperiment::assayNames(object)) {
      converted_obj <- Seurat::as.Seurat(object, counts = "counts", data = "logcounts")
    } else {
      converted_obj <- Seurat::as.Seurat(object, counts = "counts", data = NULL)
      converted_obj <- Seurat::NormalizeData(converted_obj)
      message("logcounts assay is empty. log normalization added")
    }

    # Add a compatible assay name "RNA"
    converted_obj@assays$RNA <- converted_obj@assays$originalexp

    return(converted_obj)
  }

  stop("entered 'object' is not a Seurat or SingleCellExperiment")

}

#
#' Check if cell type metadata exists
#'
#' Check to see if cell type metadata column name exist in the object,
#'   if not returns an error
#'
#' @param obj_info List returned by .panel_metadata()
#' @param cell_type_colname The metadata column name that contains the cell
#' identity annotations
#' @return returns an error message if cell_type_colname does not exist
#' @noRd

.is_cell_type_colname <- function(obj_info, cell_type_colname) {

  meta_col_names <- colnames(obj_info$meta)

    if (missing(cell_type_colname) || is.null(cell_type_colname) || cell_type_colname == "") {
      stop(sprintf("Please specify a cell_type_colname. Available options: %s",
                   paste(meta_col_names, collapse = ", ")), call. = FALSE)
    }

  if (!cell_type_colname %in% meta_col_names) {
    error_message <- paste0(
      "Cell type column '", cell_type_colname, "' not found in metadata.\n",
      "Available metadata columns: ", paste(meta_col_names, collapse = ", ")
    )
    stop(error_message, call. = FALSE)
  }
}


#' Check if cell type name exists
#'
#' Check to see if cell type  name exist in the object, if not returns an
#'   error
#'
#' @param obj_info List returned by .panel_metadata()
#' @param cell_type_name The cell type identity to highlight in UMAP
#' @param cell_type_colname The metadata column name that contains the cell
#'   identity annotations
#' @return returns an error message if cell type name does not exist
#' @noRd

.is_cell_type_name <- function(obj_info, cell_type_name, cell_type_colname) {

  meta <- obj_info$meta

  # Check for missing or empty cell_type_name
  if (missing(cell_type_name) || is.null(cell_type_name) || cell_type_name == "") {
    available_types <- unique(meta[[cell_type_colname]])
    stop(sprintf("Please specify the column cell types are stored in. Available columns: %s",
                 paste(available_types, collapse = ", ")), call. = FALSE)
  }

  cell_type_column <- meta[, cell_type_colname]

  if (!cell_type_name %in% cell_type_column) {
    available_types <- unique(meta[, cell_type_colname])
    error_message <- paste0(
      "Cell type '", cell_type_name, "' not found in column '", cell_type_colname, "'.\n",
      "Available cell types: ", paste(available_types, collapse = ", ")
    )
    stop(error_message, call. = FALSE)
  }
}

#' Check meta_group
#'
#' Check if 'meta_group' exists
#'
#' @param obj_info List returned by .panel_metadata()
#' @param meta_group The metadata column name of the variable to split the UMAP,
#' violinplot and cell frequency table by. for example, to split by disease
#' condition
#' @return returns an error message if meta_group does not exist
#' @noRd

.is_meta_group <- function(obj_info, meta_group = "") {

  meta_col_names <- colnames(obj_info$meta)

  if (missing(meta_group) || is.null(meta_group) || meta_group == "") {
    stop(sprintf("Please specify a metadata group for splitting. Available columns: %s",
                 paste(meta_col_names, collapse = ", ")), call. = FALSE)
  }

  if (!meta_group %in% meta_col_names) {
    error_message <- paste0(
      "Metadata group '", meta_group, "' not found in object metadata.\n",
      "Available metadata columns: ", paste(meta_col_names, collapse = ", ")
    )
    stop(error_message, call. = FALSE)
  }

  # Additional check: warn if meta_group has only one unique value
  meta_values <- unique(obj_info$meta[[meta_group]])
  if (length(meta_values) == 1) {
    warning("Meta group '", meta_group, "' has only one unique value (",
            meta_values, "). Plots may not be meaningful.", call. = FALSE)
  }
}

#
#' Check gene exists
#'
#' Check if gene included in object
#'
#' @param obj_info List returned by .panel_metadata()
#' @param gene Name of gene
#' @return returns an error message if gene is not found in the object
#' @noRd

.is_gene <- function(obj_info, gene) {

  gene_names <- obj_info$genes
  if (!gene %in% gene_names) {
    stop(sprintf("Gene '%s' not found in the object.\nUse `rownames(your_object)` to see all %d available genes.",
                 gene, length(gene_names)), call. = FALSE)
  }
}

#' Check cell count adequacy
#'
#' Check if there are enough cells in each group for meaningful analysis
#'
#' @param obj_info List returned by .panel_metadata()
#' @param meta_group The metadata column to group by
#' @param cell_type_colname The cell type column
#' @param min_cells Minimum number of cells required per group (default: 3)
#' @return warning if any groups have too few cells
#' @noRd

.check_cell_counts <- function(obj_info, meta_group, cell_type_colname, min_cells = 3) {
  meta_data <- obj_info$meta

  # Create cross-tabulation of cell types and meta groups
  cell_counts <- table(meta_data[[cell_type_colname]], meta_data[[meta_group]])

  # Check for groups with too few cells
  low_count_groups <- which(cell_counts < min_cells, arr.ind = TRUE)

  if (nrow(low_count_groups) > 0) {
    low_groups <- paste(
      rownames(cell_counts)[low_count_groups[,1]],
      "in",
      colnames(cell_counts)[low_count_groups[,2]],
      collapse = ", "
    )
    warning(
      "Some groups have very few cells (< ", min_cells, "): ", low_groups,
      ". Results may not be meaningful.",
      call. = FALSE
    )
  }
}


#' Check if dimension reduction embedding exists
#'
#' Check if the specified dimension reduction embedding exists in the object.
#' The name is matched ignoring case, so "umap" also finds "UMAP".
#' @param obj_info List returned by .panel_metadata()
#' @param dim_red The name of the dimension reduction embedding to check
#' @return returns an error message if the specified dimension reduction does not exist
#' @noRd
.check_if_dim_red_exists <- function(obj_info, dim_red) {
  .match_dim_red(dim_red, obj_info$reductions)
}

#' Check for and handle NAs in key metadata columns
#'
#' Check if there are NAs in the cell type and metadata group columns.
#' If found, remove those cells.
#'
#' @param panel_df Per-cell data.frame returned by .panel_data()
#' @param cell_type_colname The metadata column name that contains cell type annotations
#' @param meta_group The metadata column name to group by
#' @return The data.frame with cells containing NAs removed, or the original data.frame if no NAs found
#' @noRd

.validate_and_clean_nas <- function(panel_df, cell_type_colname, meta_group) {

  # Check for NAs in cell_type_colname
  na_celltype <- is.na(panel_df$cell_type)
  n_na_celltype <- sum(na_celltype)

  # Check for NAs in meta_group
  na_metagroup <- is.na(panel_df$group)
  n_na_metagroup <- sum(na_metagroup)

  # Check for NAs in either column
  na_either <- na_celltype | na_metagroup
  n_na_total <- sum(na_either)

  if(n_na_total > 0) {
    message("Found ", n_na_total, " cells with NAs:")
    message("  - ", n_na_celltype, " cells with NA in '", cell_type_colname, "'")
    message("  - ", n_na_metagroup, " cells with NA in '", meta_group, "'")
    message("Removing cells with NAs from analysis...")

    # Keep only the cells without NAs in either column
    cleaned_df <- panel_df[!na_either, ]

    message("After cleaning: ", nrow(cleaned_df), " cells remaining (removed ", n_na_total, " cells)")
    return(cleaned_df)
  } else {
    message("No NAs found in '", cell_type_colname, "' or '", meta_group, "' columns")
    return(panel_df)
  }
}
