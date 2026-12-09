# Prep of bundled example data
#
# The files in inst/extdata are small example objects for the vignette, package
# examples, and unit tests, from a random subset of 500 cells from the processed data set below.
#
# Source study:
# Shrestha S, et al. Combinatorial transcription factor profiles predict mature
# and functional human islet alpha and beta cells. JCI Insight.
# 2021;6(18):e151621. doi:10.1172/jci.insight.151621. Sequencing data: GEO GSE183568.
#
# Processed data set (Seurat object, 44,953 cells from 5 healthy donors):
# Zenodo doi:10.5281/zenodo.7626110, file Shrestha_jci2021.Rds (9.2 GB),
# licence CC BY 4.0.
#

library(Seurat)
library(SeuratObject)
library(SingleCellExperiment)

set.seed(2026)

# Full processed data set
source_file <- "dev/Shrestha_jci2021.Rds"
if (!file.exists(source_file)) {
  zenodo_url <- "https://zenodo.org/records/7626110/files/Shrestha_jci2021.Rds?download=1"
  download.file(zenodo_url, destfile = source_file, mode = "wb")
}

islets <- readRDS(source_file)
islets <- UpdateSeuratObject(islets)

# Sample 500 cells
selected_cells <- sample(colnames(islets), size = 500)
islets_500 <- islets[, selected_cells]
rm(islets)

# remove lowly genes to keep object small for BioCond tests
counts <- LayerData(islets_500, assay = "RNA", layer = "counts")
expressed_genes <- rownames(counts)[Matrix::rowSums(counts) > 0]
islets_500 <- islets_500[expressed_genes, ]

# reduce object more
seurat_example <- DietSeurat(islets_500, assays = "RNA", layers = "data", dimreducs = "umap")
seurat_example@commands <- list()

# save seurat
saveRDS(seurat_example, "inst/extdata/Shrestha_jci2021.500cells-seurat.Rds", compress = "xz")


sce_example <- SingleCellExperiment(
  assays = list(
    counts = LayerData(islets_500, assay = "RNA", layer = "counts"),
    logcounts = LayerData(islets_500, assay = "RNA", layer = "data")
  ),
  colData = islets_500[[]],
  reducedDims = list(
    umap = Embeddings(islets_500, reduction = "umap")
  )
)
# save sce
saveRDS(sce_example, "inst/extdata/Shrestha_jci2021.500cells-sce.Rds", compress = "xz")
