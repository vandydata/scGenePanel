#' scGenePanel - A method for generating scRNAseq multi-panel gene expression plots /
#' visuals that are focused on one gene, all cell types, and a chosen metadata
#' attribute of interest
#'
#' `scGenePanel` exports a multi-panel scRNAseq gene expression plots of
#'   UMAP clusters highlighted with user defined cell types and split view on
#'   user defined sample groups, violin plot with user defined sample groups
#'   along with tabular cell counts, ratios and expression values per sample
#'   group, in one visual
#'
#'
#' @param object A Seurat or SingleCellExperiment object. Seurat objects
#'   will be automatically updated to the current package version if needed
#' @param gene Name of gene to explore gene expression in UMAP, violin plot, and
#'   cell frequency table
#' @param meta_group The metadata column name of the variable to split the UMAP,
#'   violinplot and cell frequency table by. for example, to split by disease
#'   condition
#' @param cell_type_name The cell type identity to highlight in UMAP
#' @param cell_type_colname The metadata column name that contains the cell
#'   identity annotations
#' @param dim_red Dimension reduction embedding to use
#' @param col_palette Color palettes to choose for violinplot panel. Options
#'   are "Tableau" or RColorBrewer qualitative variables like "Dark2", "Paired",
#'   "Set1", "Set2", "Set3", "Accent" etc.
#' @param group_order User defined order of the meta_groups to be displayed
#' @param output_dir Directory where a PNG and a PDF of the panel are saved. The
#'   default `NULL` does not save any file; the returned plot can be saved with
#'   `ggplot2::ggsave()`
#' @return A ggplot object containing a multi-panel visualization with UMAP
#' plots, violin plots, and cell frequency statistics for the specified gene
#' and cell type
#' @importFrom stats quantile
#' @examples
#' # Load example pancreatic islet data (SingleCellExperiment) from package
#' example_file <- system.file(
#'   "extdata",
#'   "Shrestha_jci2021.500cells-sce.Rds",
#'   package = "scGenePanel")
#' sce_object <- readRDS(example_file)
#'
#' # Basic usage - create gene panel for insulin expression in beta cells
#' panel <- scGenePanel(
#'   object = sce_object,
#'   gene = "INS",                      # Insulin gene
#'   meta_group = "Age",                # Group by age (14y, 39y, 50y, 59y, 66y)
#'   cell_type_name = "Beta",           # Highlight beta cells
#'   cell_type_colname = "CellTypes"    # Cell type column
#' )
#'
#' \donttest{
#' # Advanced usage with custom colors and ordering, saving PNG and PDF files
#' panel_advanced <- scGenePanel(
#'   object = sce_object,
#'   gene = "GCG",                      # Glucagon for alpha cells
#'   meta_group = "Sex",                # Group by sex (F/M)
#'   cell_type_name = "Alpha",          # Highlight alpha cells
#'   cell_type_colname = "CellTypes",
#'   col_palette = "Set2",              # Custom color palette
#'   group_order = c("F", "M"),         # Custom group order
#'   output_dir = tempdir()             # Save to temp directory
#' )
#'
#' # The same example data as a Seurat object (needs the SeuratObject package)
#' if (requireNamespace("SeuratObject", quietly = TRUE)) {
#'   seurat_file <- system.file("extdata", "Shrestha_jci2021.500cells-seurat.Rds",
#'                              package = "scGenePanel")
#'   human_panc_islets <- readRDS(seurat_file)
#'
#'   somatostatin_panel <- scGenePanel(
#'     object = human_panc_islets,
#'     gene = "SST",                      # Somatostatin for delta cells
#'     meta_group = "Batch",              # Group by batch
#'     cell_type_name = "Delta",          # Highlight delta cells
#'     cell_type_colname = "CellTypes"
#'   )
#' }
#' }
#' @export

scGenePanel <- function(object,
                              gene,
                              meta_group,
                              cell_type_name,
                              cell_type_colname,
                              dim_red = "umap",
                              col_palette = "Tableau",
                              group_order = NULL,
                              output_dir = NULL) {

  # Seurat objects made with an older version are updated first
  if (inherits(object, "Seurat")) {
    object <- .update_seurat_object(object)
  }

  # Get metadata, gene names and dimension reductions from the object
  obj_info <- .panel_metadata(object)

  # Check if gene included in object
  .is_gene(obj_info, gene = gene)

  # Check if 'cell_type_colname' exists
  .is_cell_type_colname(obj_info, cell_type_colname = cell_type_colname)

  # Check if 'cell_type_name' exists
  .is_cell_type_name(
    obj_info,
    cell_type_colname = cell_type_colname,
    cell_type_name = cell_type_name
  )

  # Check if 'meta_group' exists
  .is_meta_group(obj_info, meta_group = meta_group)

  # Check if dimension reduction embedding exists, and use the name as stored in the object (e.g. "umap" vs "UMAP")
  dim_red <- .check_if_dim_red_exists(obj_info, dim_red = dim_red)

    # Check cell count adequacy for meaningful analysis
  .check_cell_counts(
    obj_info,
    meta_group = meta_group,
    cell_type_colname = cell_type_colname
  )

  # Per-cell expression, cell type, group and embedding used by the panels
  panel_df <- .panel_data(
    object,
    gene = gene,
    meta_group = meta_group,
    cell_type_colname = cell_type_colname,
    dim_red = dim_red
  )

  # Check for and clean NAs in key metadata columns
  panel_df <- .validate_and_clean_nas(
    panel_df,
    cell_type_colname = cell_type_colname,
    meta_group = meta_group
  )


  # Groups to visualize, in plotting order (factor levels, or sorted)
  levels_idents <- .ordered_levels(panel_df$group)


  # UMAP plots
  message("Step 1 - UMAP plots")
  umap <- umap_panel(panel_df,
                         cell_type_colname,
                         cell_type_name,
                         meta_group,
                         gene,
                         dim_red,
                         levels_idents,
                         group_order
                         )
  # Violin plots
  message("Step 2 - Violin plots")
  violin <- violin_sig_panel(panel_df,
                               cell_type_colname,
                               cell_type_name,
                               meta_group,
                               gene,
                               col_palette,
                               levels_idents)

  # Cell frequency table
  message("Step 3 - Table")
  table <- cellfreq_panel(panel_df,
                          cell_type_name,
                          meta_group,
                          gene)

  # Figure size in inches, based on the number of UMAP and violin panels side by side
  panel_size <- .panel_size(n_groups = length(levels_idents),
                            n_cell_types = length(unique(panel_df$cell_type)))

  message(sprintf("Step 4 - Assembling panel (suggested size for saving: %s x %s inches)",
                  panel_size$width, panel_size$height))

  # Combine figures
  figure <- .assemble_panel(umap, violin, table,
                            gene = gene,
                            cell_type_name = cell_type_name,
                            meta_group = meta_group)

  figure <- figure + ggpubr::rremove("grid")

  # Save PNG and PDF only when an output directory is given.
  # Otherwise the plot is just returned, and can be saved with ggplot2::ggsave().
  if (!is.null(output_dir)) {

    if (!dir.exists(output_dir)) {
      stop(sprintf("output_dir '%s' does not exist", output_dir), call. = FALSE)
    }

    # Sanitize file name
    cell_type_name_clean <- cell_type_name

    if(grepl("[/?!]", cell_type_name_clean)) {
      cell_type_name_clean <- gsub("[#\\/?!{}<>*'\"|=@\`]", "-", cell_type_name_clean)
      warning("Cell type name contains disallowed characters. Replacing with '-'.")
    }

    if(grepl("[ \t\n]", cell_type_name_clean)) {
      cell_type_name_clean <- gsub("[ ]", "_", cell_type_name_clean)
      warning("Cell type name contains whitespace characters. Replacing with '_'.")
    }

    file_base <- paste0("scGenePanel__", gene, "_", cell_type_name_clean, "_", meta_group, "_", dim_red)

    # Export figure
    filename <- file.path(output_dir, paste0(file_base, ".png"))
    ggplot2::ggsave(
      filename,
      plot = figure,
      width = panel_size$width,
      height = panel_size$height,
      dpi = 600,
      units = "in",
      limitsize = FALSE,
      bg = "white")
    message(sprintf("Step 5 - Plot saved: %s", filename))

    filename <- file.path(output_dir, paste0(file_base, ".pdf"))
    ggplot2::ggsave(
      filename,
      plot = figure,
      width = panel_size$width,
      height = panel_size$height,
      dpi = 600,
      units = "in",
      limitsize = FALSE,
      bg = "white",
      device = grDevices::cairo_pdf)
    message(sprintf("Step 5 - Plot saved: %s", filename))
  }

  return(figure)
}


#' Combine the UMAP, violin and table panels into one figure
#'
#' Used by scGenePanel() and by the Shiny app, so both give the same figure.
#' Each row gets a short label (A, B, C) and the rows are separated by a thin
#' line. A caption at the bottom explains each row.
#'
#' @param umap UMAP panel from umap_panel()
#' @param violin Violin panel from violin_sig_panel()
#' @param table Table grob from cellfreq_panel()
#' @param gene Name of gene
#' @param cell_type_name The highlighted cell type
#' @param meta_group The metadata column name used to split the panels
#' @param footer_text Text in the bottom right corner
#' @return A ggplot object with the full figure
#' @noRd

.assemble_panel <- function(umap,
                            violin,
                            table,
                            gene,
                            cell_type_name,
                            meta_group,
                            footer_text = "Generated by scGenePanel (Shrestha S, et al, 2024).") {

  # Thin gray line between the rows
  separator <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = 0, colour = "gray80") +
    ggplot2::theme_void()

  # The UMAP and violin panels are patchworks of several plots. They are turned into one plot first,
  # otherwise annotate_figure() only keeps the last plot.
  umap <- ggpubr::as_ggplot(patchwork::patchworkGrob(umap))
  violin <- ggpubr::as_ggplot(patchwork::patchworkGrob(violin))

  # Short label above each row
  umap_row <- ggpubr::annotate_figure(
    umap,
    top = ggpubr::text_grob(paste0("A. UMAP by ", meta_group), x = 0.01, hjust = 0, face = "bold", size = 16)
  )
  violin_row <- ggpubr::annotate_figure(
    violin,
    top = ggpubr::text_grob(paste0("B. ", gene, " expression per cell type"),
                            x = 0.01, hjust = 0, face = "bold", size = 16)
  )
  table_row <- ggpubr::annotate_figure(
    ggpubr::ggarrange(NULL, table, NULL, ncol = 3, widths = c(1, 18, 1)),
    top = ggpubr::text_grob(paste0("C. ", cell_type_name, " cells"), x = 0.01, hjust = 0, face = "bold", size = 16)
  )

  figure <- ggpubr::ggarrange(
    umap_row,
    separator,
    violin_row,
    separator,
    table_row,
    heights = c(2.8, 0.1, 3.1, 0.1, 2.1),
    ncol = 1,
    nrow = 5
  )

  # Caption explaining each row, one line per row
  caption_a <- paste0("A. UMAP of all cells for each ", meta_group, ", colored by ", gene,
                      " expression (gray: no expression). The outline marks ", cell_type_name, " cells.")
  caption_b <- paste0("B. ", gene, " expression per cell type and ", meta_group,
                      ". Brackets show pairwise Welch t-tests, Holm-adjusted ",
                      "(* < 0.05, ** < 0.01, *** < 0.001, **** < 0.0001; non-significant not shown).")
  caption_c <- paste0("C. ", gene, " expression in ", cell_type_name, " cells only, per ", meta_group,
                      ". n_expressing counts the cells with expression above 0.25.")
  # Each part is wrapped so the caption also fits in narrow figures
  caption_lines <- c(strwrap(caption_a, width = 120),
                     strwrap(caption_b, width = 120),
                     strwrap(caption_c, width = 120))
  # An empty first line gives some space between the table and the caption
  caption <- paste(c("", caption_lines), collapse = "\n")

  figure <- ggpubr::annotate_figure(
    figure,
    top = ggpubr::text_grob(
      label = paste0(gene, " expression by ", meta_group, " in ", cell_type_name, " cells"),
      face = "bold",
      size = 20
    ),
    bottom = ggpubr::text_grob(
      label = caption,
      x = 0.01,
      hjust = 0,
      size = 12
    )
  )

  figure <- ggpubr::annotate_figure(
    figure,
    bottom = ggpubr::text_grob(
      label = footer_text,
      hjust = 1,
      x = 1,
      face = "italic",
      size = 12
    )
  )

  return(figure)
}


#' Figure size for the full scGenePanel figure
#'
#' The width depends on the number of panels side by side in the widest row:
#' the UMAP row has one panel per group and the violin row one panel per cell
#' type. About 2.5 inches per panel, between 12 and 24 inches wide.
#'
#' @param n_groups Number of groups (UMAP panels)
#' @param n_cell_types Number of cell types (violin panels)
#' @return A list with `width` and `height` in inches
#' @noRd

.panel_size <- function(n_groups, n_cell_types) {

  # Number of panels side by side in the widest row
  n_columns <- max(n_groups, n_cell_types)

  # About 2.5 inches per panel plus space for the legend, between 12 and 24 inches
  width <- 2.5 * n_columns + 2
  width <- max(12, min(24, width))

  # Taller figures for wider figures, so the rows keep their proportions
  height <- 9 + width / 4

  return(list(width = width, height = height))
}
