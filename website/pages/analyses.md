gact supports result retrieval, set-based feature construction, enrichment,
association plots and interactive exploration. Its tutorials also demonstrate
statistical workflows with optional R packages. Check each tutorial for
inputs, assumptions and the method version used.

## Demonstrated workflows

| Research question | Workflow |
| --- | --- |
| Which genes have association evidence? | [VEGAS gene analysis](../Document/Gene_analysis_vegas.html) |
| Which gene sets or pathways are implicated? | [MAGMA-style gene-set analysis](../Document/Gene_set_analysis_magma.html), [Bayesian pathway prioritisation](../Document/Gene_set_analysis_bayesian_magma.html) |
| Which genes should be prioritised? | [PoPS-style ranking](../Document/Gene_ranking_bayesian_pops.html) |
| Where are plausible association signals within LD regions? | [Regional fine-mapping](../Document/Finemapping_ld_regions_blr.html) |
| How are traits genetically related? | [LD score regression](../Document/LD_score_regression.html), [CAD and T2D genetic correlation](../Document/Genetic_correlation_CAD_T2D_gcorr.html) |
| How can markers be scored in a target panel? | [Bayesian polygenic scoring](../Document/Polygenic_scoring_bayesian_linear_regression.html), [PGS Catalog example](../Document/Polygenic_scoring_pgscatalog.html) |

## Refine signals with LD and shared architecture

Use matching allele orientation, genome build and ancestry before comparing
traits. LD-score models quantify sharing at the trait level. Regional
fine-mapping uses local correlations to resolve association signals. The
joint Bayesian pathway example models multiple traits using their gene scores.
Each workflow has its own assumptions about overlap, covariance and input
sample sizes. [Recorded workloads and validation](validation.html)

## Interactive tools

`shinyIngestGWAS()` starts the packaged schema and ingestion application.
`shinyAppsDB()` exposes the existing database applications and requires the
study and result files used by the selected view.

## Export association matrices

Use the `GAlist` from [Getting started](getting-started.html#open-your-database).
With at least two studies and a new export directory, write a Z-score matrix.

```r
gact::writeMarkerStat(GAlist)
```

The default directory is `gstat/matrix/`. If it already exists, see how to
[export to a separate directory](reference.html#writemarkerstat).

## Research directions

Joint inference across ancestry groups, regulatory tissues and molecular
networks needs validated models for sample overlap, reference compatibility
and biological dependence. Those analyses are research directions. The
published worked examples establish the methods and inputs described in
their own reports.
