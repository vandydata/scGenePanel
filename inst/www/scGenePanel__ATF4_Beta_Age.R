# Example figure shown on the home tab of the Shiny app (scGenePanel__ATF4_Beta_Age.jpg)
#
# Data: Shrestha et al., JCI Insight 2021, processed Seurat object from Zenodo doi:10.5281/zenodo.7626110
# (Shrestha_jci2021.Rds, CC BY 4.0). See inst/extdata/README.md.

library(SeuratObject)
library(scGenePanel)

data <- readRDS("Shrestha_jci2021.Rds")
data <- UpdateSeuratObject(data)

# Beta, alpha, ductal and acinar cells (38,941 cells)
Idents(data) <- "CellTypes"
data <- subset(x = data, idents = c("Beta", "Alpha", "Ductal", "Acinar"))

# Create figure panel
panel <- scGenePanel(data,
                     gene = "ATF4",
                     meta_group = "Age",
                     cell_type_name = "Beta",
                     cell_type_colname = "CellTypes")

# Saved 2000 pixels wide, at the size suggested by scGenePanel(), then converted to JPEG (quality 70)
ggplot2::ggsave("scGenePanel__ATF4_Beta_Age.png", panel, width = 14.5, height = 12.625, dpi = 2000 / 14.5, bg = "white")
