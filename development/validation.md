# Development and validation record

| Phase | Findings and work | Compatibility and evidence |
| --- | --- | --- |
| 1 · Audit | Inventoried package entry points, data assets, native engines, applications, the website and benchmark evidence. Identified overlapping legacy routes and mismatched docs. | Release status and qualification are tracked in the [capability inventory](capabilities.md). |
| 2 · Consolidation | Split discovery, inspection, schemas, liftover, QC, study transactions, reference acquisition, annotations and saved results into focused files. Shared equivalent legacy and modern code and removed the shadowed feature reader. | Exported legacy entry points remain available. Historical provider choices and output conventions remain in the compatibility modules. |
| 3 · Integrity | Added installation validation, shared study journalling, recoverable study removal and Z-matrix compaction, and a consistent assembly resolver. | Existing descriptors remain readable. Removal preserves verified recipes and named exports. Writes require working filesystem locks and renames. Materialized references and unrelated tools have separate update contracts. |
| 4 · Qualification | Added synthetic tests for installation and study removal, exact retained columns, checksums, study ID reuse prevention and recovery. Added Windows/Linux CI and documentation checks. | See the local check results below. Historical method comparisons remain in `benchmarks/`. |
| 5 · Website | Added an independent homepage and topical guides, repaired tutorial setup examples, revised the AI assistant instructions and added a reproducible build. | The original tutorial and assistant URLs remain. Website review and approval precede publication. |
| 6 · Planning | Recorded existing assets, unmet requirements and incremental steps for new catalogues, features and multivariate workflows. | See the [future development plan](roadmap.md). |

## Local evidence

- Installed gact into an isolated R 4.4.3 library on Windows and compared public
  signatures with the original checkout. All 89 original exports remain. The
  only signature change is the optional descriptor path in `removeStatDB()`.
- `R CMD check --no-manual --no-vignettes` completed with zero errors, zero
  warnings and three notes. The notes concern the unavailable optional
  ggplot2 package, the existing LICENSE file format and static analysis of
  R code. The regression suite passed 1,506 assertions using an isolated
  gsim 0.17.0 build for the IGSR and NYGC fixtures. The Unix worker
  concurrency case was skipped on Windows.
- Checked both genome builds, allele flips and conflicts, full and Z-only
  study storage, preserved binary columns, retained checksums and restart
  recovery with synthetic fixtures. Published studies and research databases
  were outside the validation inputs.
- Reproduced all 22 R Markdown outputs with Pandoc 3.10, rmarkdown 2.31 and
  knitr 1.51. Checked ten generated guide pages and local links across 33
  pages. Reviewed the homepage in desktop and narrow browser viewports.
  The assistant tests verified all five copy actions and denied-clipboard
  fallbacks. The archived workshop HTML had its relative links repaired.

## CI dependency environment

The package and documentation workflow pins R 4.4.3. The public gbase source
package currently selects Rtools44 on Windows and uses R C interfaces that
failed to compile under R 4.6.2 in Actions. This pin keeps the CI dependency
installation consistent with the previously checked R 4.4 environment; it does
not qualify newer R releases. Upgrade the pin together with a compatible,
qualified public gbase source package.

Both Linux jobs install `libuv1-dev`, which the current `fs` source package
needs through the package and rmarkdown dependency chains. The workflow retains
its synthetic package check and offline documentation checks. It does not
publish packages or deploy the website.

The published gbase 0.1.14 supports the required genetic-distance and annotation
arguments, but lacks the newer optional `storage` argument. CI checks the
required arguments and reports compact-storage availability. The existing
compact-LD test explicitly skips when that optional capability is absent;
compact encoding remains covered by the separate local development-prefix
checks, not by a green released-dependency CI run. No dependency is published
by this workflow.

## Known limits

- Existing database descriptors can store absolute paths. Automatic relocation,
  transactional refresh of all downloadable components, and a complete
  provenance catalogue remain future work.
- Deep Windows temporary paths can exceed limits in native LD and reference
  workflows. The Windows checks use the system temporary directory.
- Direct source integrations require the documented files and compatible
  provider releases. Routine checks use local fixtures and recorded evidence.
- The legacy Shiny checks cover application construction and table widgets.
  They leave the full interactive analysis callbacks and optional ggplot2
  views to their respective data and method qualifications.
- Benchmark results qualify the described inputs and settings. The cleanup
  does not rerun cohorts, confirm every upstream endpoint or qualify new
  scientific analyses.

## Consolidation and inventory follow-up

The starting point was public `main` at `4dacb72` plus the existing local
modularisation and transaction work. The instruction sources consulted were
gact's `AGENTS.md`, the Gfactory task preflight and agent overview, and the R
package boundaries. The maintained contracts reviewed were the recipe scanner
and verified importer, the R manifest route, the native worker and matrix
writer, transaction fixtures, the GRCh37 and GRCh38 release registry, and
recorded numerical results in the benchmark overview.

The local changes reuse the indexed recipe validator, Ensembl release
registry, gene-set expansion and current journals. The relevant callers are
the four legacy exports, the one-line R import, inventory and removal
workflows, and the guides and assistant that document them. The bounded
checks use synthetic descriptors, prepared-recipe fixtures, exact matrix
bytes and mocked Ensembl downloads. Public inventory counts use versioned
study and panel records and selected annotation members with recorded SHA-256
fingerprints. The public website uses these sources without reading any
local or research database.

Numerical engines retain their workflow contracts. Existing benchmark
time and memory values come from the original measured runs. No new
cross-ancestry models or biological validation are inferred from the
installation, inventory or website checks.

The Windows R 4.4.3 source check used gbase 0.1.14 and the isolated gsim
0.17.0 test dependency. The checked source archive has SHA-256
`d21c6d195615b72ebd25eff23c83c3ed96a52db0300c0d1a77506b644470006`.
`R CMD check --no-manual --no-vignettes` reported zero errors, zero warnings
and three notes for optional ggplot2, the license stub and static analysis.
The full test suite passed 1,532 assertions with one Unix-only skip. The
focused suite passed 266 assertions on gbase 0.1.14. A separate gbase 0.1.3.1
run passed 39 assertions and skipped the seven cases requiring newer LD
capabilities.

Pandoc 3.10 generated 14 files and verified local links in 34 pages. The
updated GWAS tutorial and README regenerated byte-for-byte. The desktop and
mobile browser checks covered the homepage, inventory search, numeric sort,
pagination and CSV controls, the performance table and the assistant.
All six prompt-copy actions and denied-clipboard fallbacks passed.

A synthetic descriptor produced all five local inventory CSVs. The public
inventory has eight published GWAS studies, five released GRCh38 ancestry
panels, and 61 annotation archive members, with direct counts for seven
annotation objects. A fresh GenomeDK recipe count requires interactive
authentication. The guide dates the earlier count and links the local
inventory workflow. The Linux and Windows CI configuration is ready for a
remote run following review.
