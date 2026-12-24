Install gact and open your GRCh38 database descriptor.

## Install gact

Source installation requires a C++17 compiler and zlib development files. Use
the Rtools release that matches R on Windows.

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
options(repos = c(
  gsuite = "https://psoerensen.github.io/gtools/gsuite/repository",
  CRAN = "https://cloud.r-project.org"
))
remotes::install_github("psoerensen/gact")
```

In a shared R environment, use a personal library and put it first in
`.libPaths()` before installing. Install only the optional analysis packages
needed for your workflow. `gact::install_gsuite()` is available for that setup.

## Open your database

Use GRCh38 for new work. Open your saved descriptor once per R session and reuse
`GAlist` as you follow the guides.

```r
GAlist <- readRDS("GAlist.rds")  # Use your saved descriptor path.
```

Need a database? [Set up GRCh38](database.html#install-or-build).
For tutorials using the published GRCh37 dataset, open the
[GRCh37 descriptor](../Document/Download_and_install_gact_database.html).
