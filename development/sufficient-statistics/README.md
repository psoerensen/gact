# Sufficient-statistics study (local development)

Bounded S1–S8 experiments, 24 December 2026. This directory is experimental
and excluded from the gact R source package. It does not declare a new public
matrix/cache format or Bayesian engine. Production statistical computation
stays in installed gsea/gbayes/gsolve libraries. M1–M6 operators are reused
from [the adjacent study](../multilayer-matrix/README.md).

The canonical report, compact evidence, negative results and remaining gaps
are in [gminer](../../../gminer/docs/benchmarks/gact-sufficient-statistics-20261224.md).
S changes remain local and uncommitted. M1–M6 is separately committed.

## Components

- `prepare-fixture.R`: reuse maintained gact `getVEGAS()` and `getFeatureSets()`
  on four retained small RDS files. No acquisition or database mutation.
- `bootstrap.R`: compile the actual standalone gsea R adapter sources against
  installed native owners, then source the maintained R callers. This is a
  focused integration harness, not a substitute for installed-package checks.
- `focused-r.R`: small scalar/joint BayesC/R, scale, matrix-oracle, invalid-mask
  and route checks without requiring testthat. Package testthat cases also
  live in the standalone gsea R package.
- `statistics.R`: compressed M1–M6 cross-layer products; exact low-rank nuisance
  subtraction for independent observations; identity-checked RDS cache;
  feature/trait subsets; incremental traits/layers; raw chromosome moments.
- `check-adapter.R`: bounded label/control rejection checks, factor parity and
  the retained grouped-fit oracle; writes separate review evidence.
- `owner_fit.cpp`: thin study adapter to existing grouped multivariate and
  exact factorized gbayes interfaces. Priors, conditional computations,
  residual updates and covariance learning remain in gbayes. The adapter checks
  matrix axes and sampling controls and declares prepared response/feature units.
- `real-direct.R`: recovered 17,955-gene, 1,324-pathway direct/projected joint
  comparison with historical joint controls. Matrix CSC is a separate baseline.
- `reuse-study.R`: four real layers, incremental/cache oracles, two nuisance
  covariates, grouped C/R, residual learning and exact thin-QR scalar parity.
- `validation-study.R`: 22 chromosome folds, training-only count screening and
  standardization, single/joint models and training-mean baseline; a separate
  20-replicate known-truth simulation; restricted synthetic 8/16/32-trait probe.

## Reproduction

Requirements: R with Rcpp, Matrix, digest and the standalone gbayes R package;
the usual compatible C++17 toolchain; installed native gsea with its Bayesian
companion and installed gbayes/gmat/gbits/gsolve. Use compatible headers and
DLLs from the same prefix family. Set compiler/runtime PATH and request one
OpenMP/BLAS thread. Preserve the existing incremental build cache.

The examples assume the working directory is gminer. All personal input,
installation and output paths can be supplied below; nothing reads the
GenomeDK database directly during fitting. Native installation/build commands
are recorded in the report. Build the adjacent M module first using its CMake
instructions; supply its installed-owner-linked DLL/shared library below.

```powershell
$study = '../gact/development/sufficient-statistics'
$rscript = 'C:/path/to/R/bin/Rscript.exe'
$ownerPrefix = 'C:/path/to/installed-gsea-prefix'
$nativePrefix = 'C:/path/to/compatible-native-prefix'
$env:PATH = "$ownerPrefix/bin;$nativePrefix/bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:STUDY_SOURCE = 'C:/path/to/retained-small-source-files'
$env:STUDY_ANNOTATIONS = 'C:/path/to/prepared-annotation-metadata'
$env:STUDY_FIXTURE = 'build/sufficient-statistics/recovered.rds'
& $rscript --vanilla "$study/prepare-fixture.R" $env:STUDY_SOURCE $env:STUDY_FIXTURE ../gact
# Verify the four input files and output with Get-FileHash -Algorithm SHA256.
$env:STUDY_STATISTICS = "$study/statistics.R"
$env:STUDY_OWNER_FIT = "$study/owner_fit.cpp"
$env:STUDY_M_SOURCE = '../gact/development/multilayer-matrix/operators.R'
$env:STUDY_OPERATORS = 'C:/path/to/annotation_operators.dll'
$env:STUDY_OUTPUT = 'build/sufficient-statistics/new-reuse'
& $rscript --vanilla "$study/bootstrap.R" ../gsuite $ownerPrefix $nativePrefix build/sufficient-statistics/rcpp-cache "$study/reuse-study.R"
$env:STUDY_OUTPUT = 'build/sufficient-statistics/new-validation'
& $rscript --vanilla "$study/bootstrap.R" ../gsuite $ownerPrefix $nativePrefix build/sufficient-statistics/rcpp-cache "$study/validation-study.R"
$env:STUDY_REUSE_OUTPUT = 'build/sufficient-statistics/new-reuse'
$env:STUDY_CHECK_OUTPUT = 'build/sufficient-statistics/new-checks'
& $rscript --vanilla "$study/bootstrap.R" ../gsuite $ownerPrefix $nativePrefix build/sufficient-statistics/rcpp-cache "$study/check-adapter.R"
# Worker alternatives: real-direct.R and focused-r.R. real-direct.R reads the
# source files; the other workers read STUDY_FIXTURE. Use a fresh output folder.
```

The source directory needs `GWAS1_vegas.rds`, `GWAS2_vegas.rds`,
`reactome2ensg.rds`, `genesplus_annotation.rds`. The annotation directory needs
`go.rds`, `string2ensg.rds`, `stitch2ensg.rds`. Gene/statistic inputs, matrices,
individual predictions, native binaries and raw logs stay outside Git.

## Statistical and cache limits

`stat_prepare()` assumes a common complete finite response matrix and
independent rows. Its explicit nuisance W must be full rank and contain the
intended intercept. It computes all Ckl blocks, S, Q and residual scales using
n-rank(W). Tiny floating-point asymmetry is checked and averaged before strict
owner validation. Gene-covariance blocks continue through the existing gsea
GLS constructor, not this independent-row shortcut. Different coverage,
weights or gene covariance invalidate a shared C unless proved compatible.

Cache receipts include ordered rows, annotation definitions, responses,
nuisance design, transformations and provenance. SHA-256 detects accidental
content/identity changes; this is not authenticated storage for untrusted
inputs. Cache files are not portable external-pointer snapshots. Appending
traits needs original responses for old/new Q and checks their receipt.
Appending layers computes new/new and old/new blocks, retaining old/old C.
Subsets retain the parent identity; they are not independently relearned fits.

Chromosome moments are raw/unscaled. Folds sum training chromosomes first,
then center/scale and remove constant or very small training features. The
held-out outcomes never determine those transformations. Changing held-out
outcomes by +100 leaves the training statistics exactly unchanged in the check.
No posterior output becomes a new response. The gene-level Gaussian working
likelihood does not infer participant overlap, causal genes or genetic covariance.

Simulation moment intervals are mean +/- 1.96 posterior SD, not mixture
quantiles. Twenty replicates and short chains do not qualify broad calibration.
Restricted activity states change the model. The scaling probe uses synthetic
traits and eight real annotation columns; it does not demonstrate biological
prediction or hundreds/thousands-of-trait scalability.
