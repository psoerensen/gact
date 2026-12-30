A gact database brings study summaries, markers and annotations together under
a versioned assembly. Its `GAlist` descriptor records the resource paths.

## Choose a resource release

The package version identifies the software. The directory version identifies
the database structure and reference. Keep the assembly and ordered marker
and allele backbone fixed. A Reactome update stays in the same data lake.
Each GAlist names a combination of resources. An analysis also needs the
original studies, preparation evidence, model, software and seeds.

With gact 0.0.0.10, run the following in a writable installation. Replace
the example release and paths with a verified release and its local files.
The Reactome directory must contain `Ensembl2Reactome.txt` and
`ReactomePathways.txt`. For a fully local two-marker demonstration run
`Rscript --vanilla resource-versions.R` from the package examples directory
with digest installed.

```r
library(gact)
ga <- gact(task="open", dbdir=parent, version="hsa.GRCh38.0.0.1")
versions <- inventoryDB(ga, counts=FALSE)$versions
print(versions)
print(subset(versions, selected))
ga <- downloadDB(ga, "reactome", release="r91", resources=files, sha256=hashes)
ga <- gact(ga, task="select", resource="Reactome", release="r91",
           source=file.path(ga$dirs[["reactome"]], "r91"))
getFeatureSets(ga, "Pathways")
pin <- gact(ga, task="pin", release="run01")
identity <- digest::digest(file=pin, algo="sha256")
ga <- gact(ga, task="select", resource="Reactome", release="legacy")
original <- gact(task="open", GAlist=pin)
```

Supply one expected SHA-256 per local file or HTTPS URL. Staging leaves
the default unchanged. Selection prepares the affected maps, validates
them and replaces the descriptor under the writer lock. Omit `source`
to reuse an existing release. The initial fixed files keep their names
and appear as `legacy`. A failed publication can leave an unselected
directory. Inspect it and use a fresh release label for retries. Reopen
after another writer commits. Never edit retained files in place.

```r
ingestAnnotation(ga, "scores.tsv", "Scores", "variant", "rsid",
                 "quantitative", version="one")
ga <- gact(ga, task="select", resource="annotation/Scores", release="one")
ga <- ingestGWAS(ga, selection=accession, recipe_dir=recipes, storage="z")
```

Use a verified recipe and a new accession. Select an annotation explicitly
before adding another release of the same name. A single annotation is
available on open for backward compatibility. Multiple unselected releases
require a choice. No filename or date determines the latest release.

| Resource key | Supply for first selection |
| --- | --- |
| Reactome | Staged source directory or prepared pathway-to-gene RDS |
| GO, STRING, STITCH | Named lists of gene IDs in RDS format for sets and marker projections |
| Ensembl, Genes | Gene-to-transcript or Genesplus gene-to-marker RDS with compatible axes |
| network/STRING, network/STITCH | Local scored links under string or stitch with mapped protein IDs |
| annotation/Scores | Omit source after ingestAnnotation, including for signed molecular releases |
| GTEx | Omit source after prepareGTEx with a v10-compatible release label |
| LD/EUR | Omit source for an already registered sparse panel with the same ordered markers and alleles |
| packed/X/1 | Complete native population X chromosome 1 directory under marker |
| field/quality | Sealed field directory under gstat with fields.tsv, axis.tsv and the existing f64 payload |
| latent/H2 | Compatible H2 RDS under reference with matching gene order and layers |

A gene mapping that would invalidate derived sets or prepared GTEx requires
coordinated preparation. Keep the current combination until its dependencies
are compatible. A new assembly or incompatible allele axis needs a separate
reference. Keep region definitions aligned with their registered panels.

A pin saves a descriptor under `results`. Store its path and SHA-256 with
the specification. Ordinary pins reject a changed Z matrix after append.
For an exact restart across an append, pin **before** ingestion with
`retain=TRUE`. Budget space for Z, the study axis and inventory. Immutable
matrix inputs use hard links and require independent backup. Old GWAS
digests in the inventory describe history. Use the retained pin to replay
the previous collection.

```r
spec$resources$database <- pin
spec$resources$identity <- identity
gminer::gminer(spec=spec, action="plan")
```

Use the compatible gminer wrapper with a registered GWAS specification.
A changed descriptor requires a new analysis output directory.

## Open a database

Supply the parent and exact version directory name. Set `RESEARCH_DB`
to the full path of the installed version before starting R.

```r
library(gact)
db <- Sys.getenv("RESEARCH_DB")
stopifnot(dir.exists(db))
ga <- gact(task = "open", version = basename(db), dbdir = dirname(db))
stopifnot(validateDB(ga)$ok)
ga$dirs[c("marker", "matrix", "gsets")]
inv <- inventoryDB(ga, counts = FALSE)
inv$studies[, c("study_id", "column", "sample_size", "missing")]
inv$group_coverage
inv$availability
inv$fields
names(ga$memberships)
inv$gtex$summary
```

For a linked version even the default download task calls
`openResearchDB(db)`. It opens existing data and cannot populate an empty
directory. The descriptor can reference other locations. Inspect
`ga$dirs`, `ga$latent` and `inv$gtex$directory` before moving or backing up
a release. Copying its top directory alone leaves out shared inputs.

Keep study IDs in the requested order. Check field-specific availability
and missingness before selecting effects or frequencies. To distinguish an
untested gene from a negative eGene call, check GTEx10_tested as well as
GTEx10_eGene. Significant-only QTL pairs cannot establish absent effects.

## Reopen and check a database

With the `GAlist` from Getting started, check the installed marker backbone,
study inventory and default Z matrix.

```r
gact::validateDB(GAlist)
```

Preserve the expected locations of resources when reusing a descriptor.
[Getting started](getting-started.html#open-your-database) ·
[Validation and checksum options](reference.html#validatedb)

## Install or build

### Use the existing GenomeDK database

Use an authorized GenomeDK account. Open the saved GRCh38 descriptor from the
shared project in a GenomeDK R session. Confirm the location and access
permissions with the project maintainer. Import into a database where you have
write access. The prepared `recipes/recipes.tsv` lists individual recipe
files by accession and ancestry.
[GenomeDK connection guide](https://genome.au.dk/docs/getting-started/)

### Install prepared resources locally

With gact 0.0.0.9 and compatible gbase mapped LD readers, install a complete
trusted linked GRCh38 release into a new version directory. Check available
space for the full input first.

```r
ga <- gact::gact(task = "install", version = "hsa.GRCh38.0.0.1",
                 GAlist = Sys.getenv("PREPARED_DB"), dbdir = path.expand("~/gact-data"))
```

The standard GAlist records local resources. Marker and LD files live in
`marker`, study matrices and evidence in `gstat`, memberships in `gsets`,
GTEx in `gtex` and latent inputs in `reference`. The optional
`hardlink = TRUE` shares immutable files on one filesystem. Keep an
independent backup and restore at the same absolute path.
[Directory guide](https://github.com/psoerensen/gact/blob/main/inst/examples/installation.md)

For a partial GRCh38 setup, obtain an approved copy of the marker database and verified recipes
from the project maintainer, or assemble the database from the documented
prepared inputs. Keep each recipe JSON with its `recipes.tsv`. An index by
itself lists recipes and provides the metadata needed to select them. The
importer also reads the selected JSON and verifies the GWAS input checksum.
[GRCh38 reference resources](reference-data.html)

For GRCh37, the published gact snapshot includes the marker catalog, study
summaries and annotations. The recorded setup transferred 2.57 GiB, retained
3.04 GiB, and took 544.20 seconds on the recorded Windows system. Allow
additional storage for genotype panels, LD and outputs.
[Install the published GRCh37 database](../Document/Download_and_install_gact_database.html) ·
[Recorded setup workload](validation.html#recorded-workloads)

## Build a database from source annotations

Build a new GRCh38 marker and annotation database under `~/gact-data`.

```r
GAlist <- gact::gact(version = "hsa.GRCh38.0.0.1", dbdir = path.expand("~/gact-data"), task = "build")
```

The build saves `GAlist_hsa.GRCh38.0.0.1.rds` in the version directory. Use
prepared chromosome tables when you have them. Starting with raw IGSR and
gnomAD inputs requires gsim, external source access and substantial temporary
disk space. Storage and runtime depend on the input releases and which
prepared resources already exist.
[Build requirements](reference.html#gact) · [Prepare reference inputs](reference-data.html)

## Add studies

[Prepare or import selected studies](gwas.html). Imports update the study
inventory, the saved descriptor and the default Z matrix. Keep separate matrix
exports with their own provenance.

## Inspect available resources

[Browse public inventories](inventory.html). Inspect an existing database
and its recipe index with the same descriptor.

```r
inventory <- gact::inventoryDB(GAlist)
```

The result contains study availability, metadata, recipes, reference panels,
annotation counts and registered release sources. [Inventory reference](reference.html#inventorydb)
