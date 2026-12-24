A gact database includes a saved R descriptor (`GAlist`) that points to
the marker reference, studies and annotations.

## Reopen and check a database

Use the `GAlist` you opened in [Getting started](getting-started.html#open-your-database).
Check which release you opened.

```r
GAlist$version
```

Existing descriptors with absolute paths expect the database at those paths.

## Install or build

For new work, open an existing GRCh38 descriptor or
[build the GRCh38 database](#build-a-database-from-source-annotations).

For tutorials based on the published GRCh37 dataset, use the
[GRCh37 setup tutorial](../Document/Download_and_install_gact_database.html).

## Build a database from source annotations

Build a new GRCh38 database and its marker sets under `~/gact-data`.

```r
GAlist <- gact::gact(version = "hsa.GRCh38.0.0.1", dbdir = path.expand("~/gact-data"), task = "build")
```

The build saves `GAlist_hsa.GRCh38.0.0.1.rds` in the new database directory.
It reuses prepared chromosome tables when available. Starting from raw reference
data requires gsim and substantial temporary disk space.
[Build requirements and options](reference.html#gact)

## Add studies

[Import selected GWAS recipes](gwas.html#start-with-prepared-recipes).
