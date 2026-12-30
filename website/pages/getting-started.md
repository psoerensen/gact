Install gact, then choose a database with the reference build required by your
studies. Use GRCh38 for new work.

## Install gact

Source installation requires R, a C++17 toolchain and zlib development files.
On Windows, install the Rtools release that matches R. The optional analysis
packages can be installed as individual workflows require them.

```r
install.packages("remotes", repos = "https://cloud.r-project.org")
options(repos = c(
  packages = "https://psoerensen.github.io/gtools/gsuite/repository",
  CRAN = "https://cloud.r-project.org"
))
remotes::install_github("psoerensen/gact")
```

In a shared R environment, use a personal library and put it first in
`.libPaths()`. [Package installation options](reference.html#install_gsuite)

## Open your database

| Where you work | Start here |
| --- | --- |
| GenomeDK | [Open the existing GRCh38 database](database.html#use-the-existing-genomedk-database). |
| Local installation | [Use prepared components and recipes](database.html#install-prepared-resources-locally). |
| New database or source | [Build GRCh38 and scan selected studies](database.html#build-a-database-from-source-annotations). |

Open your descriptor once per R session. It records the paths of the database
resources and the build.

```r
GAlist <- gact::gact(task = "open", version = "hsa.GRCh38.0.0.1",
                     dbdir = path.expand("~/gact-data"))
```

## Import a study

With an available GRCh38 recipe, use its accession.

```r
GAlist <- gact::ingestGWAS(GAlist, "GCST90274421")
```

Check `GAlist$ingest_report` for the status, local study ID and quality-control
counts. [Get recipes and validate the import](gwas.html)
