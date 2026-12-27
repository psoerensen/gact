# UK Biobank LD qualification, LD6–LD10

**Decision.** Keep production defaults and method-specific holds. Use explicit
packed panels for signed products and sensitivity work. Prefer a matched,
covariate-compatible higher-precision reference for spectral work. Check rank,
conditioning, alignment and overlap even with FP64. No automatic repair.

## Sources and interpretation

[Zabad et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256920/),
[Zenodo 14614207](https://zenodo.org/records/14614207) and the
[VIPRS download guide](https://shz9.github.io/viprs/download_ld/) describe
the block matrices. [magenpy](https://github.com/shz9/magenpy/blob/9bfd9234232cc89ba4240e65872310b7ef2a741e/magenpy/LDMatrix.py)
stores quantised triangles. [VIPRS](https://github.com/shz9/viprs/blob/4fc183abb586a95f38870f95b4bc46505e1c2d1a/viprs/model/VIPRS.py)
has low-memory, on-demand conversion and minimum-eigenvalue controls.
Decoding does not recover pre-rounding LD. The file EUR sample count
362,063 differs from the advertised 362,446. Request options include the
Zenodo corresponding authors or the project maintainers for same-sample
FP32/64 blocks, exact inclusion, allele, covariate and pre-quantisation
metadata and reuse terms. No author contact was made.

[Pan-UKB](https://pan.ukbb.broadinstitute.org/docs/ld/index.html) uses
adjusted dosages with age, sex, interactions, age squared and ten PCs and
a 10 Mb radius. The EUR Hail globals report 420,542 participants. The
GRCh37 table has 23,960,350 entries. We acquired diagonal tiles 5584 and
10 on chromosomes 22 and 1, each 4096 markers spanning under 530 kb.
The FP64 source diagonal ranged from 0.999477 to 0.999996. Keep the original
files and explicitly standardise for correlation models. Use alternate-allele
dosage, match rsID, locus and both alleles, complement on reverse strand
and conjugate by signs for allele swaps. Pan and Zabad differ in processing,
composition and sample count. Neither is independent of Pan-UKB GWAS.

The [official catalogue](https://pan.ukbb.broadinstitute.org/docs/hail-format/index.html)
lists 43.3 T across ancestries. The EUR index lists 124,238 blocks,
up to 16.68 TB of decoded FP64 payload at full tile size. The two compressed
diagonal tiles total 135.4 MB. Extrapolating their sizes to off-diagonal
tiles is unreliable. Only bounded extracts were acquired. Follow the
[Pan terms](https://pan.ukbb.broadinstitute.org/downloads/), including UKB
conditions and prohibition of reidentification. The Zabad archive is CC BY 4.0.

## Numerical evidence

Rechecked all chromosome receipts, packed bytes, source row lengths and
block offsets. For each chromosome and panel we independently decoded the
first 128 retained markers of the first qualifying block. All 1,251,712
off-diagonal source comparisons agreed after allele orientation. Cholesky
failed and a negative mode was present in 133 of 154 source slices.

| Panel | Indefinite / 22 | Numerically rank deficient / 22 |
|---|---:|---:|
| AFR | 13 | 4 |
| AMR | 19 | 13 |
| CSA | 20 | 8 |
| EAS | 22 | 11 |
| EUR | 22 | 14 |
| EUR wide | 22 | 18 |
| MID | 15 | 6 |

The six saved 512-marker checks reproduced the earlier minima. Count
numerical rank by absolute eigenvalues above n times FP64 epsilon times
the largest eigenvalue. Counts below minus that tolerance exclude zero
modes. This explains small differences from strict sign counts. Principal
submatrix failure proves the containing matrix is indefinite. A passing
slice cannot certify the full chromosome. Allele sign conjugation and
permutation preserve eigenvalues. Removing cross-block entries by taking a
direct sum of principal submatrices of a PSD matrix preserves PSD but can
substantially change predictions. Arbitrary distance cutoffs lack this guarantee.

| Pan-matched axis | FP64 rank | Negative FP64 / FP32 / INT16 / INT8 | Negative Zabad |
|---|---:|---:|---:|
| 22, 339 markers | 339 | 0 / 0 / 0 / 54 | 21 |
| 22, 1968 markers | 1967 | 0 / 11 / 158 / 649 | 417 |
| 1, 335 markers | 335 | 0 / 1 / 4 / 85 | 49 |
| 1, 1853 markers | 1850 | 0 / 6 / 193 / 669 | 494 |

FP32 values were rounded then assessed in FP64. Its widest-slice minima
were about −9.5e−8 and −3.7e−8, compared with −0.261 and −0.330 for
INT8. On chromosome 22 the block mask alone changed random products by
13.1% on the wide axis. The chromosome 1 slice had one block. The test
isolates rounding on Pan, without attributing all Zabad error to rounding.
Exact duplicates in a separate control reduced rank by one.

Compared with repeated gmat FP32 CSR products, packed INT8 was 3.64–8.40
times faster at 100 right-hand sides and slower at one. CSR payloads were
2.98–7.41 times larger. Maximum packed error relative to decoded FP64 was
below 1.1e−13. These are five-repeat single-thread kernel timings, excluding
conversion. Earlier, widely separated markers favoured CSR. Recheck the
actual sparsity, batch size and memory budget before dispatch.

## Transformations and independent simulation

Let N(A) divide each entry by the square root of the product of its diagonal
entries. The benchmark uses N(L + 0.01 I), 0.95 L + 0.05 I, and N(L + t I)
with t = 2 sqrt(n/12)/127 as a rounding-noise sensitivity heuristic. The
last expression assumes independent uniform rounding and is no guarantee.
Spectral variants use N(U diag(f(d)) U') with f equal to max(d,0.01),
max(d,0), or d times the indicator d > 0.05. Additional candidates
multiply L by the triangular kernel max(0,1−distance/250000) or mix 95%
L with 5% exponential correlation of range 50 kb. Positions are in bp.
These are explicit benchmark copies. No source matrix changes.

The full-rank screen requires successful Cholesky, condition ≤10000,
relative Frobenius change ≤0.10 and relative whitening and inverse errors
≤0.50. These broad engineering thresholds do not certify inference.
For W = diag(d^−1/2) U' on positive supported modes, check W G W' against
identity and Y' W' W Y against Y' G^−1 Y. Here G is the generating LD.
Regression coefficients are obtained by row-normalising the precision
matrix and negating off-diagonals. Retained subspaces have a different
estimand. The unit-prior posterior mean is (L + I)^−1 Y.

On the matched 503-person regional controls, 256 independent test draws
per chromosome gave mean relative inverse error 0.00062 for INT16,
0.1055 for floored INT8 and 0.1168 for loaded INT8. Their conditional
coefficient errors were 0.00486, 0.631 and 0.815. Neither Zabad panel
passed the full numerical screen against 503-generated controls.
No universal setting was selected. Both 5% shrinkage and flooring restored
positive definiteness on the larger matched axes. Loading 0.01 failed both.

## Scientific checks and limits

* Complete rows for GWAS100 were 337/338 and 333/335. Relative product
  errors against normalised Pan were 25.2% and 24.2% for 503, 11.2% and
  3.5% for either Zabad panel and 11.3% and 3.8% after flooring.
  GWAS4/6/25/100 here are catalogue prefixes. These are reference
  sensitivity measurements, not independent predictive accuracy.
* The Pan condition estimates were 7.42e5 and 1.80e9. The Gaussian
  G-MT screen admitted only chromosome 22 for unchanged Pan at the
  1e−5 minimum eigenvalue threshold. On the same chromosome, sampling
  covariance interval coverage was 44/48 for Pan, 37/48 for flooring and
  14/43 for shrinkage with five further fits failing. The reference
  generator used genetic covariance 0.54 and sampling covariance 0 or 0.25.
* The bounded R7 control used 18 groups of 32, two independent seeds,
  400 draws per cell per seed, sample sizes 50000/30000, heritability
  0.2 and genetic correlation 0.8. Under zero overlap the matched Pan
  free-intercept rejection rate was 9% and rose to 31.75% for sparse
  effects. These small regions cannot substitute for the original
  232-window design. Regional gcorr also failed covariance recovery.
* The approved K v2 worker used four seeds 16411–16414, 300 burn-in and
  1200 retained sweeps. We changed axes and simulation LD while preserving
  fixed C and R priors. The sparse, null, polygenic and enriched draws
  were paired within each axis. Twenty-four input banks failed rounded
  Cholesky. Trace acceptance (R-hat ≤1.01, bulk ESS ≥400) was 126/152 C,
  144/152 R and 0/152 RC. Requiring all marker PIP ranges ≤0.1 left
  118, 127 and 0. At PIP ≥0.9 there were 3/18, 0/15 and 2/19 false
  calls respectively across repeated dependent scenarios including
  failed fits. RC used only the regulatory indicator with the other
  seven channels zero. These controls do not certify discovery, full
  annotation learning or credible-set resolution.
* A separate R-MT2 check retained 56/64 and 50/72 common four-marker
  groups. At 1500 sweeps the reported covariance trace thresholds
  passed 36/36 CSR, 36/36 eigen, 34/36 R and 6/36 RC. Relative sparse
  versus whitened quadratic error was below 3.2e−14. All 36 adaptive
  fits reported convergence. Six paired cases per panel and an assumed
  block structure are insufficient for ranking claims.

## Reproduction

Use the environment in [the preparation guide](README.md) with a new
private output root q. Run the scripts through qualify.sh with their
basename, using checked archives from the stated revisions. Use the
original packed collection as w. Export the frozen K root kroot (v2
worker, parent generator), oracle (R7 reference), profile_sdk, sdk,
controls, regions, renv and python. Use one CPU and 6 GiB per job.
The historical adapter is pinned to the original sealed collection and
Pan digests. Preserve the Pan job ID as pan_run for downstream jobs.

| Driver | Revision | Output rows |
|---|---|---:|
| diagnose | 022dded | 285 |
| pan | fc12e90 | 2 |
| precision | e7e32b7 | 126 |
| matched | 247a268 | 512 |
| regional | dc10279 | 490 |
| joint | 86fb63f | 222 |
| density | f2c6978 | 40 |
| r7 | 1f2391c | 32 |

The handoff driver at 7ce931e takes evidence as comma-separated
job:revision:driver:rows tuples. It verifies source archives, output
receipts and Pan digests before writing a read-only research index.
A path error and an adaptive subset lacking annotation variation stopped
two early attempts. Neither partial output entered the index. Use approved
inputs and explicit failure gates when repeating these experiments.
