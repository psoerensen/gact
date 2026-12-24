## Start with prepared recipes

Use your GRCh38 `GAlist` from Getting started. On GenomeDK the shared project
maintains a recipe index. For a local installation, obtain the approved
`recipes.tsv` and corresponding verified JSON files and put them in the
database's `recipes/` directory. The descriptor, marker backbone and import
permissions must already be in place.

The GenomeDK index held 16,119 prepared recipes on 16 December 2026. Use the
live index to see which recipes are available now.

```r
GAlist <- gact::ingestGWAS(GAlist, "GCST90274421")
```

Check `GAlist$ingest_report` for import status, coverage and QC counts.
If several recipes share an accession, use the recipe filename from the
index. Repeating an import skips a matching accession, ancestry and checksum.
[Database setup](database.html) · [Import options](reference.html#ingestgwas)

## Prepare a new recipe

Scan an explicitly selected GWAS Catalog study when a prepared recipe is
unavailable.

```r
scan <- gact::scanGWAS("GCST90274421", source = "catalog", GAlist = GAlist)
scan$review
```

Review build, ancestry, genome-wide coverage, allele direction and effect
scales. Import once the scan produces a verified recipe. For a local summary
file, use the inspection workflow. When a GRCh37 file is being imported into
GRCh38, use the verified liftover map.
[Scan options](reference.html#scangwas) · [Inspect a local file](reference.html#inspectgwas) ·
[Liftover map](reference-data.html#liftover)

## Check the result

Import verifies the input checksum, aligns effect alleles to the marker
backbone and records QC. The database keeps the original study metadata
alongside its assigned local ID. Scientific interpretation depends on study
design, sample-size information and the match between studies and reference data.

Disk space needs include the downloaded file, scratch alignment outputs and
the database. Depending on the storage mode, retain aligned summary statistics
and the Z matrix or keep the Z matrix with its recipe and metadata.
Full import runtime depends on transfer, alignment and disk throughput.
[Worked import example](../Document/Download_and_process_gwas.html)
