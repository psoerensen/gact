# Install and use a gact database

## Open the installed GRCh38 environment

For new work, start a fresh allocated Bash shell in the
GenomeDK project root. Keep existing projects on their recorded environment.
The standard installation already contains the data and packages.

```bash
source /faststorage/project/gactcore/software/research-2/activate.sh
gminer --version
gminer capabilities
gminer methods
R --vanilla
```

```r
library(gact)
library(gminer)
packageVersion("gact")    # 0.0.0.11
packageVersion("gminer")  # 0.1.33
parent <- Sys.getenv("GACT_HOME")
ga <- gact(version="hsa.grch38.0.0.2.research", dbdir=parent, task="open")
summaryDB(ga)
inv <- inventoryDB(ga, counts=FALSE)
inv$studies
inv$versions
subset(inv$versions, selected)
```

The activation selects the CI2 R coordinator and the original verified
native workers. See `$RESEARCH_HOME/environment.json` for their separate revisions.
For a safe demonstration, run the installed example in a fresh R session.
It uses temporary inputs, selects a new resource, pins it and rolls back.

```bash
Rscript --vanilla "$RESEARCH_HOME/rlib/gact/examples/resource-versions.R"
```

For scripted discovery use
`Rscript --vanilla "$RESEARCH_HOME/rlib/gact/examples/installation.R" open "$GACT_HOME" hsa.grch38.0.0.2.research`.

The independent research installation selects the default EUR LD and all
seven packed panels. Its prepared installer accepts the original linked
inventory with the known window1cm alternative and requires independent
copies. The standard GRCh38 installer still retains all alternatives.
Opening the installed database needs no linked source.

The installation and update commands below are for separately authorised
changes. Use a writable test database for practice. Never use a shared
installation as a scratch directory. Keep an independent backup.

## Install the package in a new environment

Install gact with `R CMD INSTALL --library="$R_LIBS_USER" .` from the package
root with an existing writable library on the R search path. See DESCRIPTION
for dependencies. The prepared GRCh38 example requires compatible gbase
mapped and sparse LD readers. GTEx tables use nanoparquet. gminer is
optional and runs separately.

## Choose the input once

Use [installation.R](installation.R) from this directory. The first two
commands below install and then reopen an existing collection. Set PREPARED_DB
to the absolute directory of the trusted linked GRCh38 release with its
verified resource inventory. Check space for the sum of the inventory,
GTEx, scientific evidence and working space. The target version must be absent.

```sh
Rscript --vanilla installation.R install "$HOME/gact-data" "$PREPARED_DB"
Rscript --vanilla installation.R open "$HOME/gact-data"
```

The default copies data and checks digests. Adding the argument `hardlink`
shares selected immutable files by inode on one filesystem. Both names
must stay immutable. The appendable Z matrix and rewritten metadata are
private copies. Only use independently verified, quiescent sources. A link
does not rehash the shared bytes. An interrupted install can leave an
incomplete directory. Check for the final GAlist and use a new empty target
for a retry. Custom annotations outside the prepared inventory need their
own sources and registration.

For a **source build**, use `Rscript --vanilla installation.R build "$HOME/new-data"`.
This uses gact's chromosome tables or prepares the reference inputs, builds
markers and liftover, downloads source annotations and creates sets.
It requires source access unless provided by the corresponding preparation
step. It cannot infer study selection, cohort relationships, latent references
or LD choices. For a minimal empty tree use `createDB()` instead. For a
published GRCh37 snapshot use the existing download task.

On a source build, use `downloadDB()` for selected inputs, `prepareLD()`
with matching genotype panels, `registerPackedLD()` for each prepared chromosome
and `addLDRegions()` for the chosen regions. Use `prepareMembershipDB()` under
gsets with an explicit covered axis and provenance. Register banks with
`registerMembershipDB()` each session or retain their named directories
in the descriptor. Persist changes to the versioned GAlist before opening
new sessions. Never serialize live membership handles. For GTEx see
[gtex.R](gtex.R). These steps do not reproduce curated study evidence
without the provider tables and curation used to prepare it.

## Directory contract

The pre-integration implementation at revision `80c0bfb` in
`R/create_gact.R`, the build tests and the original installation examples
define the layout. The parent contains a version such as
`hsa.GRCh38.0.0.1/`. The file `GAlist_hsa.GRCh38.0.0.1.rds` there
records the assembly, named dirs, identifiers, maps, features, downloads,
study IDs, files and panel registrations. Package and data versions are
separate. Optional directories may be empty.

| Directory | Responsibility |
| --- | --- |
| marker | Marker alleles, CPRA, genotype panels, sparse and packed LD, region definitions and indexes |
| glist | Genotype list workspace for compatible workflows |
| gstat | GWAS inventory, QC, study files, indexed matrix and study evidence |
| gsets | Identifier sets, crosswalks, membership banks and versioned annotations |
| gsea | Enrichment resources |
| gbayes | Bayesian analysis resources |
| gtex | Tissue expression, QTL sources and prepared tissue partitions |
| gwas | GWAS workspace |
| ldsc | LD score regression workspace |
| drugdb | Drug and ATC mappings |
| download | Download staging and local inputs |
| script | Workflow scripts |
| vep | Variant consequence resources |
| recipes | Verified study recipes and indexes |
| results | Derived results |
| reference | Reference tables, lookups, liftover and latent references |
| ensembl | Gene and regulatory inputs |
| string | Protein interactions |
| stitch | Chemical and protein interactions |
| reactome | Pathways |
| dgi | Drug and gene interactions |
| gwascatalog | GWAS Catalog inputs |
| diseases | Disease annotations |

## What changed during integration

DB1 and DB2 registered existing marker, study, LD, membership and H2
inputs in place. The linked GAlist borrowed paths and used symbolic links
for sets. Its side tables documented the registration. DB3 added GTEx
data under the linked root. DB4 added sealed study evidence and field
matrices there. DB5 verified the combined environment. A copy of the
linked directory alone omits many inputs. The original source build
cannot recover those additions from a version string.

Use `registerResearchDB()` and `openResearchDB()` for that development
workflow. On an installation, `gact(task = "install", ...)` uses
`createDB()` and publishes one ordinary GAlist after validation. The
existing research fields retain compatibility with readers of the study
axis, bank paths and integrity stamps. The matrix alias points inside
gstat. Sealed evidence lives in gstat/science/v1, GTEx in gtex/v10 and
packed chromosomes under marker/packed. These subdirectories separate
file formats that reuse filenames. LD views and indexes refer to local
files. Source digests and evidence identifiers distinguish relocated
receipts from the numerical data. No second registration is required.

## Work with the installed data

Use `gact(task = "open", version = "hsa.GRCh38.0.0.1", dbdir = parent)`
to restore handles each session. See the executable example for selection
by study ID, Z, LD and expression. For GWAS16 and GWAS17 choose a supported
field such as beta after inspecting `inv$fields`. Check coverage and
missingness before interpreting any value. Significant QTL pairs omit
untested and nonsignificant pairs.

After selecting and verifying a new study with `scanGWAS()`, run
`Rscript --vanilla installation.R study "$HOME/gact-data" "$ACCESSION" "$RECIPES"`
with its recipe directory. Existing matrix columns retain their order.
New studies do not inherit scientific evidence, extra fields or group
assignments. To add a quantitative TSV with id (rsID), feature and value
columns use `Rscript --vanilla installation.R annotation "$HOME/gact-data" scores.tsv Scores`.
See [annotation.R](annotation.R) for signed and other inputs.

For optional gminer analyses point the analysis specification's
`resources.database` at the version directory. Use
`gminer::gminer(spec = spec, action = "validate")` and then
`action = "plan"`. Check ancestry, overlap, scaling and model eligibility
before running any analysis. Planning does not establish eligibility.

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
gminer::gminer(spec=spec, action="validate")
gminer::gminer(spec=spec, action="plan")
# Only after checking study eligibility and authorising the analysis
# gminer::gminer(spec=spec, action="run")
```

Use the compatible gminer wrapper with a registered GWAS specification.
A changed descriptor requires a new analysis output directory.

## Recovery

Back up the complete version directory on independent storage during
a write-free interval. Include the descriptor, data, seals, provenance,
recipes, private source files, program versions and external runtime
requirements. Retain the original provider evidence separately. Restore
to the recorded absolute path, reopen and run `validateDB(ga, checksums = TRUE)`
before use. Reinstall from verified inputs for a different root. Hard
links protect against loss of one name only. An in-place write or
storage failure can affect every name.
