#' Create the Shiny server for scGenePanel
#'
#' @param data A Seurat or SingleCellExperiment object containing single cell data
#' @return A Shiny server function
#' @keywords internal
#' @importFrom shiny renderText renderPlot req updateSelectizeInput observe
#' @importFrom ggplot2 ggplot theme_void annotation_custom xlim ylim theme element_rect margin annotate
#' @importFrom ggpubr ggarrange annotate_figure text_grob rremove
#' @importFrom ggplot2 annotation_custom

create_genepanel_server <- function(data) {

  # Metadata, gene names and dimension reductions from the Seurat or SingleCellExperiment object
  obj_info <- .panel_metadata(data)

  server <- function(input, output, session) {

    # Fast gene search. INS is selected for the example data, otherwise user types one in
    default_gene <- if ("INS" %in% obj_info$genes) "INS" else character(0)
    updateSelectizeInput(
      session = session,
      inputId = "Gene",
      choices = sort(obj_info$genes),
      selected = default_gene,
      server = TRUE
    )

    # Dynamic title for full panel
    output$panelTitle <- renderText({
      req(input$Gene, input$cell_type_name)
      paste0(input$Gene, " expression in ", input$cell_type_name, " cells")
    })

    # Reactive expression to get unique cell types from selected column with counts
    get_cell_types <- reactive({
      req(input$cell_type_colname)

      # Get the selected metadata column
      if(input$cell_type_colname %in% colnames(obj_info$meta)) {
        cell_type_data <- obj_info$meta[[input$cell_type_colname]]

        # Remove NA values and get counts
        cell_type_data <- cell_type_data[!is.na(cell_type_data)]
        cell_type_counts <- table(cell_type_data)

        # Sort alphabetically by cell type name
        cell_type_counts <- cell_type_counts[order(names(cell_type_counts))]

        # Create formatted labels with counts
        cell_type_labels <- paste0(names(cell_type_counts), " (", cell_type_counts, ")")

        # Create named vector for selectizeInput (values are the actual cell types, labels show counts)
        cell_types <- stats::setNames(names(cell_type_counts), cell_type_labels)

        return(cell_types)
      }
      return(NULL)
    })

    # Reactive value to track if dropdowns are synchronized
    values <- reactiveValues(dropdowns_synced = TRUE)

    # Update the cell type choices when the cell type column changes AND when the app starts
    observeEvent(input$cell_type_colname, {
      # Mark dropdowns as not synced
      values$dropdowns_synced <- FALSE

      cell_types <- get_cell_types()

      if(!is.null(cell_types)) {
        updateSelectizeInput(
          session,
          "cell_type_name",
          choices = cell_types,
          selected = cell_types[1]
        )
      }
    })

    # Observer to mark dropdowns as synced when cell type is updated
    observeEvent(input$cell_type_name, {
      if(!is.null(input$cell_type_name) && input$cell_type_name != "") {
        values$dropdowns_synced <- TRUE
      }
    })

    # Validation function to check if inputs are ready for plotting
    inputs_valid <- reactive({
      req(input$cell_type_colname, input$cell_type_name)

      # Check if dropdowns are synced
      if(!values$dropdowns_synced) {
        return(FALSE)
      }

      # Check if selected cell type exists in the selected metadata column
      if(input$cell_type_colname %in% colnames(obj_info$meta)) {
        available_types <- unique(obj_info$meta[[input$cell_type_colname]])
        available_types <- available_types[!is.na(available_types)]
        return(input$cell_type_name %in% as.character(available_types))
      }

      return(FALSE)
    })

    # Per-cell data used by all plots, without cells that have NAs
    panel_df <- reactive({
      req(input$Gene, input$meta_group, input$cell_type_colname)

      panel_df <- .panel_data(data,
                              gene = input$Gene,
                              meta_group = input$meta_group,
                              cell_type_colname = input$cell_type_colname,
                              dim_red = input$dim_red)
      panel_df <- .validate_and_clean_nas(panel_df, input$cell_type_colname, input$meta_group)
      panel_df
    })

    # Full panel figure
    generate_full_figure <- reactive({
      req(input$Gene, input$cell_type_name, input$meta_group, input$cell_type_colname, input$color)
      req(inputs_valid())

      tryCatch({
        panel_df <- panel_df()

        # Get the levels for the metadata group
        levels_idents <- .ordered_levels(panel_df$group)

        message("Generating UMAP panel...")
        umap <- umap_panel(panel_df = panel_df,
                           cell_type_colname = input$cell_type_colname,
                           cell_type_name = input$cell_type_name,
                           meta_group = input$meta_group,
                           gene = input$Gene,
                           dim_red = input$dim_red,
                           levels_idents = levels_idents)

        message("Generating violin panel...")
        violin <- violin_sig_panel(panel_df = panel_df,
                                   cell_type_colname = input$cell_type_colname,
                                   cell_type_name = input$cell_type_name,
                                   meta_group = input$meta_group,
                                   gene = input$Gene,
                                   col_palette = input$color,
                                   levels_idents = levels_idents)

        message("Generating cell frequency table...")
        table <- cellfreq_panel(panel_df = panel_df,
                                cell_type_name = input$cell_type_name,
                                meta_group = input$meta_group,
                                gene = input$Gene)

        message("Combining panels...")

        # Same figure layout as scGenePanel()
        figure <- .assemble_panel(umap, violin, table,
                                  gene = input$Gene,
                                  cell_type_name = input$cell_type_name,
                                  meta_group = input$meta_group,
                                  footer_text = "Generated by scGenePanel Interactive Viewer")

        figure <- figure + ggpubr::rremove("grid")

        message("Full panel generated successfully!")
        figure

      }, error = function(e) {
        message("Something broke assembling the multi-panel: ", e$message)
        .error_plot(e$message)
      })
    })

    output$fullPanel <- renderPlot({
      generate_full_figure()
    }, height = 800, width = 1000)

    # Individual UMAP plot
    generate_umap_plot <- reactive({
      req(input$Gene, input$cell_type_name, input$meta_group, input$cell_type_colname, input$color)
      req(inputs_valid())

      tryCatch({
        panel_df <- panel_df()
        umap_panel(panel_df = panel_df,
                   cell_type_colname = input$cell_type_colname,
                   cell_type_name = input$cell_type_name,
                   meta_group = input$meta_group,
                   gene = input$Gene,
                   dim_red = input$dim_red,
                   levels_idents = .ordered_levels(panel_df$group))
      }, error = function(e) {
        .error_plot(e$message)
      })
    })

    output$plot1 <- renderPlot({
      generate_umap_plot()
    }, height = 600, width = 800)

    # Individual Violin plot
    generate_violin_plot <- reactive({
      req(input$Gene, input$cell_type_name, input$meta_group, input$cell_type_colname, input$color)
      req(inputs_valid())

      tryCatch({
        panel_df <- panel_df()
        violin_sig_panel(panel_df = panel_df,
                         cell_type_colname = input$cell_type_colname,
                         cell_type_name = input$cell_type_name,
                         meta_group = input$meta_group,
                         gene = input$Gene,
                         col_palette = input$color,
                         levels_idents = .ordered_levels(panel_df$group))
      }, error = function(e) {
        .error_plot(e$message)
      })
    })

    output$plot2 <- renderPlot({
      generate_violin_plot()
    }, height = 500, width = 1000)

    # Individual Table
    generate_table_plot <- reactive({
      req(input$Gene, input$cell_type_name, input$meta_group, input$cell_type_colname, input$color)
      req(inputs_valid())

      tryCatch({
        table_result <- cellfreq_panel(panel_df = panel_df(),
                                       cell_type_name = input$cell_type_name,
                                       meta_group = input$meta_group,
                                       gene = input$Gene)

        # Convert grob to a plot that Shiny can render
        if (!is.null(table_result) && inherits(table_result, "grob")) {
          ggplot2::ggplot() +
            ggplot2::theme_void() +
            ggplot2::theme(
              plot.margin = ggplot2::margin(20, 20, 20, 20),
              panel.background = ggplot2::element_rect(fill = "white", color = NA)
            ) +
            ggplot2::annotation_custom(table_result, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
            ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1)  # explicit limits for full stretching
        } else {
          ggplot2::ggplot() +
            ggplot2::theme_void() +
            ggplot2::annotate("text", x = 0.5, y = 0.5,
                              label = "No expression data found for this combination",
                              size = 6, color = "gray50")
        }
      }, error = function(e) {
        .error_plot(e$message)
      })
    })

    output$plot3 <- renderPlot({
      generate_table_plot()
    }, height = 600, width = 1000)

    # Figure size for the full panel downloads, based on the number of groups and cell types
    full_panel_size <- reactive({
      req(input$meta_group, input$cell_type_colname)
      groups <- obj_info$meta[[input$meta_group]]
      cell_types <- obj_info$meta[[input$cell_type_colname]]
      .panel_size(n_groups = length(unique(groups[!is.na(groups)])),
                  n_cell_types = length(unique(cell_types[!is.na(cell_types)])))
    })

    # File names like scGenePanel_INS_Beta_2026-12-10.png
    download_filename <- function(prefix, file_type) {
      paste0(prefix, "_", input$Gene, "_", input$cell_type_name, "_", Sys.Date(), ".", file_type)
    }

    # Download handlers
    # Full Panel downloads
    output$downloadFullPNG <- downloadHandler(
      filename = function() download_filename("scGenePanel", "png"),
      content = function(file) .save_plot(file, generate_full_figure(), "png",
                                          full_panel_size()$width, full_panel_size()$height)
    )
    output$downloadFullPDF <- downloadHandler(
      filename = function() download_filename("scGenePanel", "pdf"),
      content = function(file) .save_plot(file, generate_full_figure(), "pdf",
                                          full_panel_size()$width, full_panel_size()$height)
    )

    # UMAP downloads
    output$downloadUmapPNG <- downloadHandler(
      filename = function() download_filename("UMAP", "png"),
      content = function(file) .save_plot(file, generate_umap_plot(), "png", width = 10, height = 8)
    )
    output$downloadUmapPDF <- downloadHandler(
      filename = function() download_filename("UMAP", "pdf"),
      content = function(file) .save_plot(file, generate_umap_plot(), "pdf", width = 10, height = 8)
    )

    # Violin plot downloads
    output$downloadViolinPNG <- downloadHandler(
      filename = function() download_filename("Violin", "png"),
      content = function(file) .save_plot(file, generate_violin_plot(), "png", width = 12, height = 6)
    )
    output$downloadViolinPDF <- downloadHandler(
      filename = function() download_filename("Violin", "pdf"),
      content = function(file) .save_plot(file, generate_violin_plot(), "pdf", width = 12, height = 6)
    )

    # Table plot downloads
    output$downloadTablePNG <- downloadHandler(
      filename = function() download_filename("Table", "png"),
      content = function(file) .save_plot(file, generate_table_plot(), "png", width = 10, height = 6)
    )
    output$downloadTablePDF <- downloadHandler(
      filename = function() download_filename("Table", "pdf"),
      content = function(file) .save_plot(file, generate_table_plot(), "pdf", width = 10, height = 6)
    )
  }

  return(server)
}


#' Plot shown in the app instead of a figure when things go sideways
#'
#' @param error_message The error message to show
#' @return A ggplot with the error message in red
#' @noRd

.error_plot <- function(error_message) {
  ggplot2::ggplot() +
    ggplot2::theme_void() +
    ggplot2::annotate("text", x = 0.5, y = 0.5,
                      label = paste("Error:", error_message),
                      size = 5, color = "red")
}


#' Save a plot downloaded from the app
#'
#' @param file File path given by the download handler
#' @param plot The plot to save
#' @param file_type "png" or "pdf"
#' @param width,height Dimensions in inches
#' @return Nothing, the plot is written to `file`
#' @noRd

.save_plot <- function(file, plot, file_type, width, height) {
  if (file_type == "png") {
    ggplot2::ggsave(file, plot = plot, device = "png", width = width, height = height, units = "in",
                    dpi = 300, bg = "white")
  } else {
    ggplot2::ggsave(file, plot = plot, device = grDevices::cairo_pdf, width = width, height = height,
                    units = "in")
  }
}
