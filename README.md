
<!-- README.md is generated from README.Rmd. Please edit that file -->

# gact

gact is an independent R package for creating, managing and analysing
genomic associations of complex traits and diseases. It brings
genome-wide association study (GWAS) summary statistics, reference
genotypes and biological annotations into a common, build-aware
database.

- Inspect, harmonise and store GWAS results with study metadata,
  provenance and quality-control reports.
- Prepare marker catalogues, genotype panels, LD matrices, scores and
  regions.
- Build gene and marker sets from pathways, molecular interactions and
  other annotations.
- Retrieve association evidence, construct features and analyse traits
  with the included tools and documented R workflows.

[Documentation website](https://psoerensen.github.io/gact/) · [Getting
started](https://psoerensen.github.io/gact/guide/getting-started.html) ·
[Tutorials](https://psoerensen.github.io/gact/guide/tutorials.html) ·
[Function
reference](https://psoerensen.github.io/gact/guide/reference.html) · [AI
assistant](help.html) · [Release history](NEWS.md)

## Install

Source installation requires a C++17 toolchain and zlib headers. On
Windows, use the Rtools release for your version of R.

``` r
install.packages("remotes", repos = "https://cloud.r-project.org")
options(repos = c(
  gsuite = "https://psoerensen.github.io/gtools/gsuite/repository",
  CRAN = "https://cloud.r-project.org"
))
remotes::install_github("psoerensen/gact")
```

Set up or open a GRCh38 database for new work. The database and optional
analysis packages are installed separately. [Getting
started](https://psoerensen.github.io/gact/guide/getting-started.html)
