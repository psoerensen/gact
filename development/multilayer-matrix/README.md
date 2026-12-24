# Experimental multilayer annotation matrix study

This directory is an isolated M1–M6 study. It leaves the gact package's
public API and dependencies intact. gact's current designMatrixDB() and
Matrix provide references. Installed gsea prepares binary-set sufficient
statistics; installed gbayes/gsolve own ridge and Bayesian fitting.

The prototype compares sparse implicit-unit memberships, 64-bit bitsets,
runs of row indices and a per-column adaptive choice. Weighted sparse and
continuous dense columns are supported separately. External pointers are
process-local and must be reconstructed from their metadata after restart.
The RDS encodings in the experiment are reproducibility artifacts, not
proposed production file formats. File reads use the existing gact
column-major little-endian FP64 convention.

## Reproduce

Use an existing isolated R library containing gbase, gbayes and Matrix.
Build against installed compatible gsea, gbayes and gsolve. On a configured
toolchain:

```sh
cmake -S development/multilayer-matrix -B /scratch/matrix-study-build \
  -DR_HOME=/path/to/R -DCMAKE_PREFIX_PATH=/path/to/installed/native/prefix
cmake --build /scratch/matrix-study-build --parallel 2
Rscript development/multilayer-matrix/check.R \
  /scratch/matrix-study-build/annotation_operators.so \
  development/multilayer-matrix/operators.R /scratch/matrix-study-check
Rscript development/multilayer-matrix/benchmark.R \
  /scratch/matrix-study-build/annotation_operators.so \
  development/multilayer-matrix/operators.R /path/to/annotation-samples \
  . /scratch/matrix-study-results
Rscript development/multilayer-matrix/prepare-demo.R \
  /path/to/annotation-samples /scratch/matrix-demo-input.rds
Rscript development/multilayer-matrix/demonstrator.R \
  /scratch/matrix-study-build/annotation_operators.so \
  development/multilayer-matrix/operators.R /scratch/matrix-demo-input.rds \
  /scratch/matrix-demo-results
Rscript development/multilayer-matrix/supplement.R \
  /scratch/matrix-study-build/annotation_operators.so \
  development/multilayer-matrix/operators.R /path/to/annotation-samples \
  /scratch/matrix-supplement
```

Use .dll on Windows and the configured single-/multi-configuration output
directory. Windows Rtools builds and bounded numerical tests were executed;
the Linux recipe has not been executed in this study. Set the installed
native library path and R_LIBS_USER explicitly. Set OPENBLAS_NUM_THREADS=1
and OMP_NUM_THREADS=1 before launching R; product calls separately test one
and four native workers. Every evidence directory must be new.

The real-annotation input directory contains go.rds, reactome2ensg.rds,
string2ensg.rds, stitch2ensg.rds, drug2ensg.rds and the retained
GRCh38_genesplus_annotation.rds coordinate sample. No download is performed.
Real gene identifiers and memberships are preserved. Invalid/duplicate
memberships are counted explicitly before binary construction. Responses,
signed weights, continuous annotations and marker positions are labelled
simulated. The gene-coordinate supplement uses actual chromosome-one gene
boundaries with synthetic marker positions.

layout-study.py accepts an existing compiled gminer infrastructure benchmark
and a new output directory. It reuses that experimental implementation
unchanged rather than introducing a disk engine. It is an optional historical
comparison; the annotation operator and gact package do not depend on gminer.

The canonical report linked from the gminer benchmark index records actual
builds, fixture hashes, outcomes, failures and limitations. Passing these
tests establishes bounded algebra/integration parity, not scientific
calibration, genome-scale qualification or a production storage selection.

## Measured outcome

The [M1–M6 study report](../../../gminer/docs/benchmarks/gact-multilayer-matrix-20261224.md)
and its compact supporting tables record the executed comparisons and recommended
integration boundary. The canonical report is independent of access to the large
local artifacts. This study remains experimental.
