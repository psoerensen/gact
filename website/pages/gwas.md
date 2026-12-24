## Start with prepared recipes

The GenomeDK GRCh38 collection lists **16,119 prepared GWAS recipes** in
`recipes.tsv` as of 16 December 2026. Choose a study from the index.

Use the GRCh38 `GAlist` you loaded in [Getting started](getting-started.html#open-your-database).
Replace the example accession with yours. Use the recipe filename if the
accession appears more than once.

```r
GAlist <- gact::ingestGWAS(GAlist, "GCST90274421")
```

Check `GAlist$ingest_report` for import status and issues.

## Prepare a new recipe

| Input | Where to start |
| --- | --- |
| Local file you need to map | `inspectGWAS()` previews columns and produces a review table. |
| Pan-UK Biobank or GWAS Catalog study | `scanGWAS()` prepares recipes for selected studies. |
| Studies already listed in a manifest | [`runGWASManifest()`](reference.html#rungwasmanifest) uses your manifest. |

For GRCh37 source files going into a GRCh38 database, use the matching
[liftover map](reference-data.html#liftover). For a worked example with a
local file, see the [GWAS ingestion tutorial](../Document/Download_and_process_gwas.html).
See the [function reference](reference.html) for options and storage details.
