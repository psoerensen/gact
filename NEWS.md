# Development version

* 0.0.0.11 registers the independent GRCh38 research database for ordinary
  opening and prepared installation with default EUR LD and seven packed
  panels. Standard and linked database identifiers remain supported.

* Version 0.0.0.6 adds linked local GRCh38 registration, validation, inventory
  and selective access. Shared release inputs are protected by the principal
  database write interfaces.
* `ingestAnnotation()` stages versioned sparse annotations and signed summaries.
  `annotationLinks()` exposes reusable biological relationships and
  `registerAnnotationDB()` reopens a selected version.

* `validateDB()` checks the stored genome build, marker backbone, GWAS inventory
  and default Z matrix. Verify recorded study checksums with `checksums = TRUE`.
* `inventoryDB()` reports installed studies and reference data, verified recipes
  and annotation counts. Inventory and ingestion share the recipe validation code.
* `removeStatDB()` uses the common GWAS recovery journal to update the inventory,
  descriptor, study files and default Z matrix. An optional `descriptor` argument
  identifies the saved RDS. Older descriptors can omit QC paths. A summary-file
  path cannot point to default matrix files or transaction metadata.
* R study ingestion uses the same restart recovery as native imports. Study IDs
  are assigned above the saved high-water mark after a study is removed.
* The active `getFeatureStat()` interface is now documented accurately. Legacy
  download and annotation builders share the Ensembl source list and marker-set
  expansion while retaining their historical file layouts.

* `GAlist <- ingestGWAS(GAlist, selection)` returns the updated descriptor
  after import. Import issues and warnings appear in the console, with the
  full per-study report in `GAlist$ingest_report`.
  Dry runs with `import = FALSE` continue to return the readiness report.

# gact 0.0.0.4

* Complete study metadata, including checksums and optional recipe paths, before
  writing `GWAS_information.csv`. Successive studies and metadata-only entries
  retain equal column lengths; omitted sample sizes remain missing.
* Remove the unused inline Shiny application and its eager `readxl` attachment
  from package loading. The packaged ingestion application remains available.
* Require the repaired gbase source release. Installation still uses the public
  gsuite R repository followed by `remotes::install_github("psoerensen/gact")`
  and `gact::install_gsuite()`.
