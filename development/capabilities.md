# gact capability inventory

This inventory describes the source checkout. Published data, package
availability and validation evidence have separate version boundaries.
The [function index](../guide/reference.html) enumerates every public R
export from the package namespace.

| Area | Implementation and public entry points | Evidence and delivery status |
| --- | --- | --- |
| Database creation and administration | `gact()`, `createDB()`, `list_gact_versions()`, `downloadDB()`, `check_downloads()`, `summaryDB()`, `validateDB()` and `inventoryDB()`. `GAlist` records paths, metadata, marker identities and resources. | GRCh37 has a published database. GRCh38 uses an existing descriptor or local build, with separately published genotype panels. Fixtures cover installed file and matrix status, recipe validation and annotation memberships. |
| Resource acquisition | Version registry, Zenodo fetch and digest checks, provider-specific downloads, provenance logs and archive installation. `downloadDB_old()` and `downloadDB_v0()` preserve legacy resource locations and outputs. | Integrity coverage varies by provider. Checked reference receipts and study manifests offer stronger content identity than URL and file-size logs alone. |
| GWAS discovery and preparation | `panUKBManifest()`, `scanGWAS()` and `inspectGWAS()` read provider metadata or bounded data previews and record source-specific mappings and verified recipes. | Synthetic and mocked coverage for provider matching, metadata, review status, reusable recipes and release-specific filters. A preview is limited to the inspected range. |
| Harmonisation and study storage | `detectStatSchema()`, `normalizeStatSchema()`, `validateStatSchema()`, `qcStatDB()`, `recodeStat()`, `ingestStatDB()`, `runGWASManifest()`, `ingestGWAS()`, `updateStatDB()`, `removeStatDB()`, `getGWAS()`, `getMarkerStat()`, `writeMarkerStat()`. | Tests cover R and C++ scope, allele flips, duplicate conflicts, missing quantities, QC counts, full and Z-only storage, rollback, recoverable removal and binary matrix export. |
| Genomic references and liftover | `downloadReferenceInputs()`, `prepareIGSRMarkers()`, `buildMarkerDB()`, `packageReference()`, `packageMarkerDB()`, gnomAD packaging and lookup installation, `buildLiftoverMap()`, `verifyGWASBuild()`, `liftGWASStats()`, `packageLiftoverMap()`. | GRCh38 local autosomal builds use supported IGSR, UCSC and gnomAD inputs. The map covers its indexed variants and verifies assembly and alleles. Archive and mapping tests use small reference fixtures. |
| Genotypes, LD and regions | NYGC prepare/merge/build functions, `addLDPanels()`, `addLDRegions()`, `prepareLD()`, `prepareLDSC()`, `getLDscores()` and study-matrix LD mappings. | Tests compare small BED panels, signed sparse LD and scores. Compact int16 storage rounds pairwise LD; prepared score accumulation precedes rounding. EUR/EAS use published GRCh37 and lifted GRCh38 regions with persistent backbone and sparse-panel row indexes. GRCh38 coverage and EUR alignment are recorded in inst/extdata/ld-regions/README.md. Optional deterministic contiguous merges use aligned panel counts and preserve original region identities. Population-specific independence remains unverified. |
| Annotation construction | `createSetsDB()`, modular functions for Ensembl, regulation, pathways, STRING, STITCH, disease, drug, OMIM, GWAS and PubMed; `createMarkerSetsDB()`. Older set builders retain historical input and output contracts. | Build-aware tests cover gene/regulatory coordinates and membership. Some historical downloads and licences require manual review. |
| Annotation and feature access | `getFeatureSets()`, `getMarkerSets()`, `mapSetsDB()`, `designMatrixDB()`, `getFeatureDB()`, `getGTX()`, `getVEP()`, gene/interaction/drug lookups and annotation joins. | Dense binary design matrices, indexed memberships and source-specific tables are available. No common sparse weighted catalogue exists. Some direct services and archived files require external inputs. |
| Statistical and bioinformatic workflows | `getVEGAS()`, `getFeatureStat()`, `hgtSets()`, `hgtestDB()`, `simPathway()`, QQ and Manhattan plots, legacy GSEA/BLR summaries. Tutorials exercise fine-mapping, PoPS, MAGMA-style enrichment, scoring and correlation with optional analysis packages. | Preserved local analyses. Historical evidence is specific to the stated package versions, workloads and numerical checks. Separate gminer workflows remain experimental. |
| Applications | Packaged `shinyIngestGWAS()`, legacy database dashboards through `shinyAppsDB()`, interactive tables and external linking. | Ingestion helper tests cover schema and QC. Dashboard operation depends on the selected database and results. |
| Native C++ | `src/gwas_worker.cpp` implements bounded preview, catalog/index reads, aligned GWAS writing, liftover and filesystem guards. `src/write_z_matrix.cpp` implements aligned study-matrix export and LD mappings. | Native worker tests cover supported formats, exact small matrices, marker identity and failure cases. Validated benchmark prototypes remain archived separately. |
| Tutorials, benchmarks and AI assistant | `Document/` tutorials and published snapshots, `benchmarks/` provenance and archived prototypes, `assistant/` portable instructions and launch page. | HTML generation and local links are checked separately from scientific examples. Assistant tests exercise payloads and fallbacks. |

## Audit findings

- The old downloaders and set builders have partly overlapping behavior and
  unique archived layouts, remote sources and output conventions. Shared
  inventory parsing, Ensembl sources and transfer loop, ID mapping and
  gene-to-marker expansion now use one implementation where outputs match.
  The legacy downloaders preserve their two Ensembl destinations and names.
  Legacy exports remain usable.
- Two `getFeatureStat()` definitions existed in the same file. The active
  signature is now the sole definition. The older documentation described
  filters the active reader never applied.
- Legacy GRCh37 descriptors, current GRCh37 downloads and locally built
  GRCh38 databases use separate release identifiers. Historical benchmark
  identifiers remain recorded as run provenance.
- Several workflows intentionally use different engines. `runGWASManifest()`
  defaults to the R engine, which accepts mappings outside the native TSV or
  verified recipe profile. `ingestGWAS()` uses the native pathway. Frequency
  filtering and allele-strand modes differ by route and input evidence.
- The default R manifest route leaves the validated native worker unused for
  sources eligible for verified recipe ingestion. Select those studies with
  `ingestGWAS()` to use the native alignment and append path. Retain the R
  route for input layouts and metadata semantics outside that profile.
- The compiled matrix export in `src/write_z_matrix.cpp` uses known marker
  order and aligned effect alleles to write columns and LD mappings.
  `src/gwas_worker.cpp` verifies and aligns source records, maps builds,
  checks provider filters and stages aligned outputs. The two readers share
  tabular concepts but enforce different input contracts. Their negative and
  positive fixtures justify retaining both at their current entry points.
- LD preparation requires a gbase interface that accepts genetic-distance
  windows. The published gbase 0.1.14 exposes that interface and its mapped
  readers. The earlier package dependency floor still supports the core
  database and GWAS flows. The LD preparation calls check their required
  capabilities before opening source panels.
- The archived native harmonisation prototype used a preserved historical R
  reference. The production native worker has its own acceptance tests and
  QC policy. Historical timing ratios cannot qualify today’s import routes.
- `getFeatureStat()` and several legacy APIs retain arguments used by earlier
  workflows. Interfaces, defaults and object layouts are documented in the
  installed help. Changing their semantics requires migration evidence.
- The legacy Shiny application can construct its interface through the
  package namespace. Some server callbacks still reference historical
  `getMarkerSetsDB`, `getMarkerStatDB` and `getSetsDB` helpers. Their expected
  marker index and result shapes require workflow-specific fixtures before
  those callbacks can be migrated.
- Existing descriptors store absolute paths and some historical analyses
  assume fixed result filenames or source snapshots. `validateDB()` detects
  missing paths, the core study identities and incomplete default matrix
  state. Optional resources keep their workflow-specific checks.
- R and native ingestion and study removal use the common recovery journal.
  General reference builds and ancillary annotation writes retain separate
  staging conventions. Full database-wide transaction coverage remains open.
- `assertthat`, `XML`, and `RCurl` were listed in package metadata without
  live calls from the package. Those declarations were removed. The legacy
  application uses Shiny and DT namespace imports, and declares ggplot2 for
  the two plotting views that already used it. Ensembl and STRING lookups
  use the package's existing curl dependency.

## Downstream gbayes qualification repair (25 December 2026)

The installed gact downstream interface checks passed 264 assertions against
the repaired gbase/gbayes working-tree candidate. The complete gbayes source
check passed 8,189 assertions with zero errors/warnings, two notes and three
optional skips. Existing preparation/fitting contracts and native methods are
reused. The tested I1-I8 infrastructure has a separate development checkpoint;
this evidence does not publish those interfaces or establish biological/HPC
qualification. See the [repair report](../../gminer/docs/benchmarks/gbayes-qualification-repair-20261225.md)
for build/source identities, original failures, commands and exclusions.


## Scalable infrastructure in local development

Ordinary package interfaces now expose sparse/native designs, persistent bounded
FP64 matrix reads, common-mask C/S/Q preparation, verified atomic caches,
trait/layer increments and training-only chromosome holdouts. Inference delegates
to the existing gbayes samplers with dense, sparse-low-rank or exact-factor
coordinates. gsea raw multivariate preparation is an explicit eligible route;
correlated-gene GLS remains gsea-owned. See the [I1–I8 inventory and scope](infrastructure/README.md)
for measured local qualification and pending GenomeDK/scale checks. Existing
dense/list interfaces remain supported; no release or biological qualification
is inferred from numerical integration.
