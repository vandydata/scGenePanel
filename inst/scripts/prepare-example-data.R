# Preparation of the bundled example data
#
# The files in inst/extdata are small example objects for the vignette, package
# examples, and unit tests. They are not a complete analysis data set and should
# not be used for biological inference.
#
# This script made inst/extdata/Shrestha_jci2021.500cells-seurat.Rds and
# inst/extdata/Shrestha_jci2021.500cells-sce.Rds: a random subset of 500 cells
# (seed 2026) from the processed data set below. Run it from the package root.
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
# Needs the Seurat, SeuratObject and SingleCellExperiment packages, and about
# 30 GB of memory to load the full data set.

library(Seurat)
library(SeuratObject)
library(SingleCellExperiment)

# Full processed data set. It is downloaded from Zenodo if it is not there yet (9.2 GB).
source_file <- "dev/Shrestha_jci2021.Rds"
if (!file.exists(source_file)) {
  zenodo_url <- "https://zenodo.org/records/7626110/files/Shrestha_jci2021.Rds?download=1"
  download.file(zenodo_url, destfile = source_file, mode = "wb")
}

islets <- readRDS(source_file)
islets <- UpdateSeuratObject(islets)

# Random subset of 500 cells
set.seed(2026)
selected_cells <- sample(colnames(islets), size = 500)
islets_500 <- islets[, selected_cells]
rm(islets)

# Keep only the genes with at least one count in these 500 cells, to keep the files small
counts <- LayerData(islets_500, assay = "RNA", layer = "counts")
expressed_genes <- rownames(counts)[Matrix::rowSums(counts) > 0]
islets_500 <- islets_500[expressed_genes, ]
message("Example data: ", length(expressed_genes), " genes x ", ncol(islets_500), " cells")

# Seurat example: log-normalized data, cell metadata, PCA and UMAP
seurat_example <- DietSeurat(islets_500, assays = "RNA", layers = "data", dimreducs = c("pca", "umap"))
saveRDS(seurat_example, "inst/extdata/Shrestha_jci2021.500cells-seurat.Rds", compress = "xz")

# SingleCellExperiment example: raw counts, log-normalized data, cell metadata, PCA and UMAP.
# The log-normalized data of the published object is used as logcounts, so both examples give the same
# expression values. In that data, background (ambient) expression of strongly expressed genes such as INS,
# GCG and SST is set to 0 in cells where it is not truly expressed, so it differs from log-normalizing the
# raw counts.
sce_example <- SingleCellExperiment(
  assays = list(
    counts = LayerData(islets_500, assay = "RNA", layer = "counts"),
    logcounts = LayerData(islets_500, assay = "RNA", layer = "data")
  ),
  colData = islets_500[[]],
  reducedDims = list(
    pca = Embeddings(islets_500, reduction = "pca"),
    umap = Embeddings(islets_500, reduction = "umap")
  )
)
saveRDS(sce_example, "inst/extdata/Shrestha_jci2021.500cells-sce.Rds", compress = "xz")
