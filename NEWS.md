# scGenePanel 0.99.2

Follow-up to the Bioconductor review (accepted in 0.99.1).

* `utils` and `grDevices` are now listed in Imports
* Shiny app defaults no longer depend on the example data
* Shiny server
  * Per-cell data is computed once and shared by all plots
  * Full panel now shows the error message when things go kaput
  * Refactoring function to smaller helpers

# scGenePanel 0.99.1

Changes in response to the first Bioconductor review
(https://github.com/Bioconductor/BiocContributions/issues/188).

## Dependencies

* Seurat and scCustomize are no longer dependencies. SingleCellExperiment objects are used directly (`colData()`,
  `reducedDim()`, `logcounts()`), without conversion to Seurat.
* Seurat objects are read with SeuratObject, which is now in Suggests and only needed for Seurat input.
* Removed the unused cowplot, gridExtra and grid imports.
* Depends on R (>= 4.6.0). License is AGPL-3.

## Bug fixes

* SingleCellExperiment objects without a `logcounts` assay are now log-normalized from `counts` (same as Seurat's
  LogNormalize). Before, the normalization fallback failed silently and raw counts were plotted.
* The significance stars of the violin plots were cut off by the y axis limits and are now shown.
* The Shiny app finds its images with `system.file()` instead of the working directory.
* `cellfreq_panel()` no longer changes the global flextable defaults.
* The small-group warning no longer lists cell types or groups that were removed by subsetting (unused factor levels).

## Changes

* `scGenePanel()` returns the figure and only writes PNG and PDF files when `output_dir` is given. File paths are
  built with `file.path()`. It prints a suggested figure size, based on the number of groups and cell types.
* UMAP and violin panels are drawn with ggplot2. All UMAPs use the same axes and color scale.
* Violin plot p-values are adjusted for multiple comparisons within each cell type (Holm method), and each group keeps
  the same color in every cell type.
* The figure has row labels (A, B, C), separators and a caption explaining each row.
* Only one warning for groups with few cells.
* `create_genepanel_ui()` is split into small helper functions. Removed dead and commented-out code.

## Data and documentation

* New example data: 500 cells of the published Shrestha et al. (2021) data set (Zenodo doi:10.5281/zenodo.7626110,
  CC BY 4.0), as a SingleCellExperiment and as a Seurat object. `inst/scripts/prepare-example-data.R` makes them from
  the Zenodo file, and `inst/extdata/README.md` gives their provenance, licence and de-identification.
* Vignette: installation with BiocManager, main example on a SingleCellExperiment showing the real figure, a section
  explaining each part of the figure, and a Seurat example.
* Removed the man pages of internal helpers (`discrete_col_palette()`, `.check_if_dim_red_exists()`). The remaining
  internal Shiny functions are documented with `@keywords internal`.

# scGenePanel 0.99.0

## New Features

* Initial Bioconductor submission
* `scGenePanel()`: Main function for generating multi-panel gene expression visualizations
* `scGenePanelShiny()`: Interactive Shiny application for exploratory analysis
* Support for both Seurat and SingleCellExperiment objects
* Automatic Seurat object version updating for compatibility
* Comprehensive input validation with helpful error messages
* Integrated UMAP, violin plot, and summary table visualizations
* Customizable color palettes and grouping options

## Documentation

* Comprehensive package documentation with examples
* Detailed vignette demonstrating package usage
* Complete test suite covering error conditions and edge cases

## Dependencies

* Compatible with Seurat 4.x and 5.x
* Supports SingleCellExperiment objects from Bioconductor
* Minimal external dependencies for easy installation
