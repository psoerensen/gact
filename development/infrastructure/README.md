# Scalable infrastructure: I1–I8 development

Started 25 December 2026 on the primary main checkouts. Local milestone;
The follow-up gbayes qualification repair passes its full local source check;
see the scoped status and evidence link below.
These interfaces and measurements are local development, not a released
capability or a new biological result. Existing databases remain read-only.

## Reuse decisions

The M1–M6 and S1–S8 studies supply the predecessor and negative evidence.
Matrix CSC was faster for some full preparation workloads; native packed
storage is therefore explicit rather than an unconditional default.
Independent-observation projection uses P=I-UU', with orthonormal nuisance
columns U. Correlated-gene GLS keeps the existing gsea contract.

| Owner | Maintained capability checked | Reuse decision / genuine gap |
| --- | --- | --- |
| gact | designMatrixDB, getFeatureSets, getMarkerStat, writeMarkerStat; M1/S studies | Integrate sparse membership, bounded prepared reads and C/S/Q through the ordinary installed package; retain old interfaces and original data. |
| gminer | Association matrix access, region slices, checkpoint/restart and LD sharing | Same FP64 column-major payload and already aligned axes; no new LD calculation or alignment. Workflow-specific restart remains gminer-owned. |
| gmat | IndexedMatrixReader, sparse LD disk readers and CSR | Extend indexed reader beyond arbitrary 1M/10K limits; add finite-value missingness and process-local shared verification. Existing CSR and disk LD are reused unchanged. |
| gbits | Generic binary/ternary PackedMatrix, PackedSelection/Transform, gsolve adapter | Directly reuse generic binary packing and design adapter; no new packed format. |
| gsolve | Dense, CSC, factor and concatenated RectangularOperator, streaming, workspaces | Reuse all existing operators. Add missing implicit-unit/interval, affine and arithmetic product operators. Composite means column concatenation, not multiplication. |
| gbayes | CrossProducts, GaussianResidual, exact/truncated factors, scalar/joint samplers, continuation | Ordinary dense C/S/Q delegates to installed blr/mblr. Exact CSC design plus low-rank nuisance residuals now reuse the owner contract. Exact-factor R descriptors reuse existing factorized inference; no new sampler. |
| gsea | Direct multivariate binary-set products; gene-covariance/GLS preparation | Eligible independent binary direct products are a reference/explicit route. Preserve covariance/nuisance eligibility; do not silently substitute independent observations. |
| greml | Allocation-free single-step resource plan; separate retained/operator/solver allowances | Reuse planning principles and shared operators. Its pedigree/APY planner is not mathematically a general annotation planner; do not call it with invented pedigree dimensions. |
| glma | Gene-evidence preparation, aligned native association tests | Input producer; original gene statistics retained. Not an annotation regression engine. |
| gcorr | Prepared common-sample summaries and sparse regional LD | Compatible numerical-resource consumer; regional orchestration remains gminer. |
| gmap | Prepared mapping regions and gmat SparseLdDiskReader | Compatible shared resource lifetime and bounded LD access. No change to statistical method. |
| gimp | Ridge/spectral imputation, prepared LD callers | Reuse same CSR slice upstream. Not an annotation operator implementation. |
| gshare | Indexed exchange descriptors and delegated gmat reads | Protocol/provenance reference only; gact does not gain a runtime dependency on gshare. |
| gscore | Summary/genotype fit consumers and prediction targets | Compatible downstream prepared-coordinate consumer, subject to its own coding/likelihood contract. |
| gsim | Seeded truth-isolated native/R fixtures | Controlled numerical scaling; real source responses remain separate. |
| gsuite | Independent task R packages and portable source recipe | Task-neutral bindings in gbase; inference stays in gbayes/gsea. No dependency on the root product package. |
| gmethods | Method/theory indexes and retained matrix/statistical experiments | Mathematical and experimental references, never a runtime dependency. |
| gfactory | Reuse lookup and task instructions | Development discovery only; not a build, runtime or public evidence dependency. |

Instructions consulted: gact/gminer/gsuite/gmat/gsolve/gbits/gbayes AGENTS,
the shared development preflight and owner method inventories. References
checked include the earlier Matrix, compressed membership and exact
sufficient-statistic comparisons; independent oracles use explicit dense
residualization and unchanged owner inference with matched controls.

## Current ordinary interfaces

```r
# Existing biological annotations; caller declares the aligned row universe.
X <- designMatrixDB(GA, feature="Pathways", rowFeatureID=gene_ids,
                    format="sparse")
op <- designMatrixDB(GA, feature="Pathways", rowFeatureID=gene_ids,
                     format="operator", representation="unit")
scores <- gbase::matrix_product(op, Y)     # X'Y; all axes checked
C <- gbase::matrix_crossprod(op)           # tiled, output budget admitted

resource <- openMarkerStat(GA, memory_mb=1024)
Z <- readMarkerStat(resource, rows=regional_rows, studyID=c("GWAS1","GWAS2"))
closeMarkerStat(resource)
# getMarkerStat(..., what="z", format="matrix") reuses one current resource.

plan <- planStatistics(list(reactome=X), Y, memory_mb=1024)
ss <- prepareStatistics(list(reactome=X), Y, assembly="GRCh38",
                        provenance="declared input manifest", cache_dir="statistics-cache")
fit <- fitStatistics(ss, method="bayesC", nit=1000, nburn=200,
                     nchains=2, ncores=1, seed=10)
```

The existing dense designMatrixDB default and list/data-frame score readers
are unchanged. New operator/matrix routes require a capable installed gbase;
they do not require gminer, GeneSuite Standalone, gshare or a database rebuild.

## Implementation, integration and qualification

| Stage | Implemented/integrated | Qualification boundary |
| --- | --- | --- |
| I1 | All 18 owner/source/interface inventories above | Focused audit and implemented gaps; no inferred qualification of downstream scientific models. |
| I2 | Installed gbase dense/CSC/unit/packed/factor/composite/product/affine/interval adapters; ordinary gact explicit operator route | Native and installed-R numerical tests; all five retained real collections benchmarked against Matrix and M1. Packed is slower on these sparse memberships. Ordinary GO/Pathways/ProteinComplexes/ChemicalComplexes dispatch verified. |
| I3 | Shared gmat verification session, checked extents, finite-value mask, independent persistent streams; installed gbase/gact readers | Installed fixtures and native >1M-row/>10K-column tests pass. Full GRCh38/HPC qualification pending authentication. |
| I4 | Common masks, QR projection, cross-layer C/S/Q, verified atomic cache and lock receipts, trait/layer additions, subset, standalone verified reopen and partition moments | Explicit residualization, cache corruption/exclusion/recovery and incremental/holdout tests pass. Real chromosome holdout matches fresh training preparation. |
| I5 | Existing scalar/joint blr/mblr through dense, sparse-low-rank and exact-factor descriptors | Focused C/R parameter-learning and continuation parity; retained real full Matrix/direct and bounded four-route posterior comparisons pass. Generic packed memberships are an operator option, not a heterogeneous packed/CSC sampler. |
| I6 | Inspectable managed-memory admission; Matrix default, direct fallback, explicit Matrix/direct/gsea/factor overrides | Real time/process-tree memory recorded separately. Estimates exclude the runtime/unrelated caller objects and do not enforce an OS RAM ceiling. No universal speed model or packed promotion. |
| I7 | Persistent immutable resources, caller scratch, native concurrency, cache exclusion/recovery, owner chain workers and same-build restart | Whole-workflow one/two-worker and serialized continuation checks pass locally. Small jobs/cache/increments can be slower. Distributed-filesystem crash semantics and cross-build restart remain outside qualification. |
| I8 | Installed ordinary gact R entry points | Real retained gene statistics and five annotation families exercised locally. Additional regulatory/expression collections, full remote Z and HPC qualification remain pending. |

The canonical [I1–I8 evidence report](../../../gminer/docs/benchmarks/gact-infrastructure-20261225.md)
contains tested source identities, provenance, all timing/memory definitions,
posterior agreement, failures and negative results. Numerical integration is not
biological calibration. The original frozen gene fixture remains unlocated; this
milestone uses the separately fingerprinted recovered-source fixture from S1–S8.

## Explicit preparation and reproduction

`prepareStatistics(..., route="auto")` retains Matrix when admitted and selects
direct sparse fallback when the dense Gram is unaffordable and layers are sparse.
`route="direct"` also accepts mixed dense/sparse layers by an explicit CSC
conversion. It represents the exact projected design, not a truncated factor.
`route="gsea"` reuses installed direct multivariate raw moments for binary
memberships and intercept-only nuisance. General nuisance/GLS does not silently
use this route. `route="factor"` requires full-rank positive-definite C and retains
all factor directions; dependent annotations must use Matrix/direct or an
explicit compatible thin factor through gbayes. Subsetting preserves original
scales; appending to a factor resource requires re-preparing its factor.

`partitionStatistics` retains raw C/S/Q and nuisance moments by chromosome or
another declared observation partition. `trainingStatistics` combines training
partitions before projection/scaling. `readStatistics(cache_dir, identity)` verifies
file size/hash before deserializing and enforces a managed-memory allowance.
Native handles are process-local and must be reopened after serialization.

Portable helpers (all require new output paths and installed candidate packages):

```text
Rscript benchmark-operators.R ANNOTATIONS M1_DLL M1_R NEW_OUTPUT 0
Rscript qualify-normal-designs.R ANNOTATIONS NEW_CSV
Rscript benchmark-statistics.R RETAINED_FIXTURE ANNOTATIONS NEW_OUTPUT Matrix
Rscript benchmark-statistics.R RETAINED_FIXTURE ANNOTATIONS NEW_OUTPUT direct
Rscript qualify-statistics-routes.R RETAINED_FIXTURE NEW_OUTPUT
Rscript qualify-cache-concurrency.R NEW_OUTPUT
Rscript qualify-focused.R REPOSITORIES_ROOT
```

The operator helper uses real memberships and seeded simulated responses.
The statistics helper uses two retained responses, fixed matched priors, then
explicitly simulated additional traits for preparation scaling. The four-route
helper explicitly selects independent real features rather than truncating an
eigenspace. Input databases remain read-only. Source-package tarballs exclude this
development directory; run these helpers from the owner checkout.

## Cache and memory contract

Caches bind the full ordered axes, common mask, original response and layer
bytes, nuisance design, assembly, provenance and scaling. They store raw
moments as well as projected/scaled summaries. Readers verify the content
receipt. A lock directory is acquired atomically, a candidate is written and
read back, then the complete directory is renamed on the same filesystem.
No partially written candidate is accepted. A crashed process leaves its
owner receipt; inspectStatisticsCache reports it. Explicit recovery requires
the observed owner receipt and an assertion that the process/job stopped,
then preserves the interrupted directory under a separate name.

This is process/crash recovery, not a guarantee of persistence through
power loss or a distributed filesystem with weaker rename semantics.
Storage hardware/fsync guarantees and an HPC filesystem contention test
remain separate. Hashes detect accidental modification; they do not prove
scientific provenance or defend against a malicious writer.

The planner includes input objects, dense raw/projected blocks, temporary
copies, QR workspace, validation, metadata, workers and chain/trace payloads.
It refuses an unaffordable dense full-layer C rather than silently allocating
it. R/runtime overhead, unrelated caller objects and opaque BLAS workspace
remain additional. Peak whole-process/process-tree measurements must be
reported separately. Representation overrides do not change the statistical
model. No new layout, approximate eigenspace or biological result is selected
automatically.

Receipted static-source continuation covers supplied C/S/Q, individual and
sparse-LD summary C/R inference with matching native/source/R runtime identity.
The follow-up gbayes full source check passes with zero errors/warnings and
two notes; gact downstream interface and continuation checks also pass against
the repaired packages. See the [qualification repair](../../../gminer/docs/benchmarks/gbayes-qualification-repair-20261225.md).
The original 20-failure inventory and prior gact/gbase checks remain historical
evidence. These results are local and unreleased; HPC and biological
qualification exclusions above remain unchanged.
