# scGenePanel <a href="https://github.com/vandydata/scGenePanel"><img src="inst/www/logo.svg" align="right" height="138"  alt="scGenePanel website"/></a>

<!-- badges: start -->

[![Bioconductor candidate](https://img.shields.io/badge/Bioconductor-candidate-blue.svg)](https://bioconductor.org/packages/devel/bioc/)
[![License: AGPLv3](https://img.shields.io/badge/License-AGPL%20v3-blue.svg)](https://www.gnu.org/licenses/agpl-3.0)

Multi-panel visualization for single cell expression data

<!-- badges: end -->

## Overview

scGenePanel creates a multi-panel visualization for various gene expression metrics on user defined gene, sample group and cell types using single-cell RNAseq data.

## Features

1. A multi-panel plot that contains:
   1. UMAP: Visualize cluster of cells, split by cell identity of interest and highlighted cell type of interest
   2. Violin plot: Visualize gene expression, colored by cell identity of interest and split by cell type of interest
   3. Tabular plot: Quantify cell counts, cell frequency ratio and quantiles of gene expression per cell identity of interest
2. Accepts two commonly used input data object (Seurat, SingleCellExperiment) via `object `parameter
3. "Tableau" or "RColorBrewer" discrete qualitative color palettes options available via `col_palette` parameter
4. Order of cell identity of interest can be changed via `group_order` parameter
5. Shiny version to explore gene expression data interactively


## Installation

From Bioconductor (once the package is available)

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("scGenePanel")
```

From Github repository (once publicly available)

```R
library(devtools)
install_github("vandydata/scGenePanel")
```

From local Git clone

```R
install.packages("/path/to/scGenePanel", repos = NULL, type = "source")
# with dependencies
install.packages("/path/to/scGenePanel", repos = NULL, type = "source", dependencies = TRUE)
```

## Development

```
# at startup
devtools::load_all() # from package dir, loads but doesn't install

# after edits
devtools::document()
devtools::load_all()
```

Day-to-day work goes to GitHub only (`origin`). The local repository has no Bioconductor remote on purpose, so
`git push` and the VS Code Sync button can never send anything to Bioconductor by accident.

## Sending a new version to Bioconductor

scGenePanel is on Bioconductor, at `git@git.bioconductor.org:packages/scGenePanel` (branch `devel`). Only push there
when a version is ready to be released.

1. Merge the changes into `main` and push `main` to GitHub.
2. Bump the version in `DESCRIPTION`. Without a version bump Bioconductor builds the package, but users don't get the
   new version.
   - Before the first Bioconductor release: 0.99.2, 0.99.3, ...
   - After the first release, Bioconductor itself sets devel to 1.1.0. Then bump the last number: 1.1.1, 1.1.2, ...
3. Add an entry to `NEWS.md`.
4. Check the package, from the package folder:
   ```r
   devtools::document()
   devtools::test()
   devtools::check()
   BiocCheck::BiocCheck(".")
   ```
   No errors or warnings (the known BiocCheck notes on function length, line length and indentation are fine).
5. Commit, push to GitHub, then push `main` to Bioconductor's `devel` branch, with the full address:
   ```
   git push origin main
   git push git@git.bioconductor.org:packages/scGenePanel main:devel
   ```
6. Check that Bioconductor received it: the commit shown here must be the same as `git log -1`.
   ```
   git ls-remote git@git.bioconductor.org:packages/scGenePanel devel
   ```
7. The next day, check the build report: https://bioconductor.org/checkResults/devel/bioc-LATEST/scGenePanel/.
   Bioconductor builds devel about once a day, on Linux, macOS and Windows. The package must stay free of errors.

Notes:

- Pushing needs an SSH key registered in BiocCredentials (https://git.bioconductor.org/BiocCredentials/, with the
  maintainer email). Test with `ssh -T git@git.bioconductor.org`; it must list `R W packages/scGenePanel`.
- After a Bioconductor release, there is also a `RELEASE_3_xx` branch for that release. It only takes bug fixes, with
  their own version bump (e.g. 1.0.1), pushed with
  `git push git@git.bioconductor.org:packages/scGenePanel <branch>:RELEASE_3_xx`. New features go to `devel` only.
- More details: https://contributions.bioconductor.org/git-version-control.html
