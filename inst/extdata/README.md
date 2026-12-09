# scGenePanel example data

`Shrestha_jci2021.500cells-seurat.Rds` and `Shrestha_jci2021.500cells-sce.Rds`
contain the same small example of a processed healthy human pancreatic-islet
single-cell RNA-seq data set, as a Seurat object and as a SingleCellExperiment
object. They are used for package examples, the vignette, and
automated tests.

## Provenance

The examples were derived from the healthy human-islet scRNA-seq data reported
by Shrestha S, et al. *Combinatorial transcription factor profiles predict
mature and functional human islet alpha and beta cells*. JCI Insight.
2021;6(18):e151621. doi:10.1172/jci.insight.151621. Sequencing data are
available through GEO accession GSE183568.

The processed data set of this study (a Seurat object with 44,953 cells from 5
healthy donors) is publicly available on Zenodo, doi:10.5281/zenodo.7626110,
file `Shrestha_jci2021.Rds`.

The examples are a random subset of 500 cells of this data set (seed 2026),
keeping the genes with at least one count in these cells. They were made with
`inst/scripts/prepare-example-data.R`. They must not be used for biological
inference.

## Licence and redistribution

The source data set is distributed on Zenodo under the Creative Commons
Attribution 4.0 International licence (CC BY 4.0). The data come from
de-identified human pancreatic islet donors and contain no personally
identifying information. The example objects may be redistributed under the
terms of CC BY 4.0, with attribution to Shrestha et al. (2021) as cited above.
