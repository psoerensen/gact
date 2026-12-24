## Recorded workloads

The archived runs used an Intel Core i7-1365U, about 16 GiB RAM and Windows
with R 4.4.1. Exact software versions and thread settings are in each report.
Peak memory is the resident process working set. Read the scope of each clock
before comparing workloads.

| Workflow | Measured input or scope | Elapsed | Peak resident memory |
| --- | --- | ---: | ---: |
| GRCh37 database setup | 2.57 GiB transferred, 3.04 GiB retained | 544.20 s | 2.68 GiB |
| VEGAS regional gene analysis | 2 traits, 17,862 genes per trait, 503 EUR reference individuals. Inclusive analysis clock | 899.94 s | 5.88 GiB |
| LDSC for CAD and T2D | 7,221,923 common marker rows. Fit with inputs loaded | 9.28 s | 3.02 GiB |
| Bayesian MAGMA-style pathway prioritisation | 17,955 gene scores, 1,324 sets. Single-trait whole call | 6.07 s | 0.16 GiB |
| Bayesian MAGMA-style joint pathway prioritisation | The same gene and set counts. Two-trait whole call | 68.86 s | 0.52 GiB |
| Regional BayesC | 5,000 simulated people, 37,991 markers. Four regional fits from prepared LD | 5.48 s | 0.56 GiB |
| Total polygenic score application | 2,000 simulated recipients, 50,000 available SNPs, four threads | 3.78 s | 155.7 MiB |

[Phase timings and protocols](../Document/Benchmark_overview.html) ·
[Scoring comparisons](../Document/Benchmark_scoring_details.html) ·
[Bayesian pathway and PoPS records](../benchmarks/results/20261019-direct-cross-products/README.md)

## Validation evidence

- The retained VEGAS and MAGMA gene comparison matched gene IDs and marker
  counts for all 17,862 genes per trait. Rank correlations were about 0.999
  for both traits, with significance differences at some genes. [Gene analysis comparison](../Document/Benchmark_overview.html)
- A simulated association panel tested 37,991 markers after filtering. The
  recorded LOCO runs returned an `ok` status for all markers. [Simulation and fit scopes](../Document/Glma_linear_and_mixed_models_simulated_data.html#association-results)
- Synthetic package checks exercise schema and allele alignment, descriptor and
  study transactions, reference builds, native matrix output and annotation
  membership. The historical R harmonisation reference is available for
  comparison. [Harmonisation comparison](../benchmarks/README.md)

Scientific qualification depends on the study design, reference panel,
model, diagnostics and evaluation scope. Each result applies to its stated
inputs and software version.
