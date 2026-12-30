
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
[Data
inventories](https://psoerensen.github.io/gact/guide/inventory.html) ·
[Tutorials](https://psoerensen.github.io/gact/guide/tutorials.html) ·
[Function
reference](https://psoerensen.github.io/gact/guide/reference.html) · [AI
assistant](help.html) · [Release history](NEWS.md)

gact keeps a persistent genomic and biological data lake. The original
folders under `hsa.GRCh38.0.0.1` stay in place. Each resource can have
several retained releases. GAlist records which compatible releases to use.
See the [installation guide](inst/examples/installation.md) and
[local example](inst/examples/resource-versions.R) for selection and replay.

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

Use GRCh38 for new work. Open an existing GenomeDK descriptor, install
prepared resources locally, or build a database from source. With a
matching recipe and a loaded `GAlist`, import a study in one call.

``` r
GAlist <- gact::ingestGWAS(GAlist, "GCST90274421")
```

Check `GAlist$ingest_report` for the status and quality-control counts.
[Installation and recipe
routes](https://psoerensen.github.io/gact/guide/getting-started.html)

### Install and open GRCh38

Use gact 0.0.0.9 and a trusted, complete prepared release. Set `parent`
to a writable parent with no existing version directory. Use
`task = "build"` instead for a new marker and annotation build from
source. Study and LD preparation are separate steps on that route.

``` r
v <- "hsa.GRCh38.0.0.1"
ga <- gact::gact(GAlist = prepared, version = v, dbdir = parent, task = "install")
ga <- gact::gact(version = v, dbdir = parent, task = "open")
stopifnot(gact::validateDB(ga)$ok)
gact::summaryDB(ga)
gact::inventoryDB(ga, counts = FALSE)$studies[, c("study_id", "column")]
```

For releases with scientific metadata, `inventoryDB()` joins the study
catalogue to provider evidence. Inspect `$availability` for source status,
`$groups` and `$relationships` for related studies, and `$fields` for
indexed subsets. Use `openMarkerStat(ga, field = "beta", memory_mb = 4096)`
only for registered effects. The default field remains signed Z.

With a TSV containing `id`, `feature` and `value`, ingest scores once and
read selected one-based positions. Use the exact forward effect/other
allele order for CPRA. The source assembly must match the database.

``` r
ga <- gact::ingestAnnotation(ga, "scores.tsv", "Scores", "variant", "cpra",
                             "quantitative", assembly = "GRCh38")
bank <- ga$memberships$Scores
rows <- head(gact::membershipInfo(bank)$covered)
gact::readMembershipDB(bank, rows, 1)
```

See the [directory and recovery guide](inst/examples/installation.md),
[installation example](inst/examples/installation.R),
[linked development guide](inst/examples/research.md) and
[executable annotation example](inst/examples/annotation.R) for supported
schemas, molecular states, positional mapping and recovery.

On a source build without GTEx v10, use `downloadDB(ga, "gtex", release = "v10")` and
`prepareGTEx()` once. Reopen with `gact(task = "open", version = v, dbdir = parent)` and select a tissue
with `getGTX(ga, "V10", tissue = "Liver", resource = "expression")`.
See the [installation and access checks](inst/examples/gtex.R).

### Experimental biological ranking

With standalone gbayes built against the matching profile-training SDK,
run the [worked GWAS example](inst/examples/prioritize.R) and see
`?prioritizeGWAS`. Use small aligned LD blocks. Larger native benchmarks
can run separately in gminer. Neither gminer nor a full suite installation
is required for this workflow.
