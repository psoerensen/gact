Open your GRCh38 `GAlist` in [Getting started](getting-started.html#open-your-database).
For examples with study IDs from the published GRCh37 database, open its descriptor.
The simulated workflows give their own input files.

## Prepare a dataset

| Tutorial | What you will prepare |
| --- | --- |
| [Set up a GRCh38 database](database.html#install-or-build) | The database for new work |
| [Open the published GRCh37 database](../Document/Download_and_install_gact_database.html) | The dataset used in earlier tutorials |
| [Process 1000 Genomes panels](../Document/Process_1000G.html) | Ancestry-specific reference genotypes |
| [Compute sparse LD](../Document/Compute_sparseLD_1000G.html) | LD matrices for gene analysis, scoring and fine-mapping |
| [Import GWAS summary statistics](../Document/Download_and_process_gwas.html) | A documented study mapping, aligned statistics and QC |
| [Impute missing summary statistics](../Document/Impute_summary_statistics.html) | Reference-aligned Z scores and imputation diagnostics |

## Analyse associations

| Tutorial | Focus |
| --- | --- |
| [VEGAS gene analysis](../Document/Gene_analysis_vegas.html) | Gene-level association evidence |
| [MAGMA-style gene-set analysis](../Document/Gene_set_analysis_magma.html) | Classical pathway enrichment |
| [Bayesian MAGMA](../Document/Gene_set_analysis_bayesian_magma.html) | Single- and multiple-trait pathway prioritisation |
| [PoPS-style gene ranking](../Document/Gene_ranking_bayesian_pops.html) | Chromosome-held-out ridge, BayesC and BayesR models |
| [Individual-level association](../Document/Glma_linear_and_mixed_models_simulated_data.html) | Linear regression and LOCO mixed models |
| [Individual-level Bayesian regression](../Document/Gbayes_individual_level_simulated_data.html) | BayesC and BayesR on simulated data |
| [Advanced Bayesian regression](../Document/Gbayes_individual_level_simulated_data_advanced.html) | Mixture diagnostics and continuation |
| [Fine-mapping with simulated data](../Document/Finemapping_bayesian_linear_regression_simulated_data.html) | A known-truth Bayesian regression example |
| [Fine-mapping with real data](../Document/Finemapping_bayesian_linear_regression_real_data.html) | Summary statistics and matching LD |
| [Fine-mapping by LD region](../Document/Finemapping_ld_regions_blr.html) | Regional evidence and diagnostics |
| [Bayesian polygenic scoring](../Document/Polygenic_scoring_bayesian_linear_regression.html) | Estimate and use weights from summary statistics |
| [PGS Catalog example](../Document/Polygenic_scoring_pgscatalog.html) | Apply a published score to a prepared panel |
| [LD score regression](../Document/LD_score_regression.html) | Genetic variance and related parameters |
| [CAD and T2D genetic correlation](../Document/Genetic_correlation_CAD_T2D_gcorr.html) | Genome-wide and regional covariance |

## Workshops and benchmarks

- The Danish Bioinformatics Conference workshop presents integrative genomics and polygenic scoring. [Workshop slides](../Document/workshop_slides.html) · [PDF demonstration](../Document/workshop_slides.pdf)
- The Bayesian Linear Regression course includes theory, slides and practical R examples. [Course materials](https://psoerensen.github.io/bayesian-linear-regression/)
- Recorded timings and result comparisons use specified methods, inputs and package versions. [Benchmark overview](../Document/Benchmark_overview.html)

## Funding
These notes and scripts are prepared in the BALDER project funded by the ODIN platform. ODIN is sponsored by the Novo Nordisk Foundation (grant number NNF20SA0061466)

## References

1. Rohde PD, Sørensen IF, Sørensen P. qgg: an R package for large-scale quantitative genetic analyses. *Bioinformatics* 36:8 (2020). https://doi.org/10.1093/bioinformatics/btz955

2. Rohde PD, Sørensen IF, Sørensen P. Expanded utility of the R package, qgg, with applications within genomic medicine. *Bioinformatics* 39:11 (2023). https://doi.org/10.1093/bioinformatics/btad656

3. Shrestha et al. Evaluation of Bayesian Linear Regression Models as a Fine Mapping Tool. *Submitted* (2024) https://doi.org/10.1101/2023.09.01.555889

4. Bai et al. Evaluation of multiple marker mapping methods using single trait Bayesian Linear Regression models. *BMC Genomics* 25:1236 (2024). https://doi.org/10.1186/s12864-024-11026-2

5. Gholipourshahraki et al. Evaluation of Bayesian Linear Regression Models for Pathway Prioritization. *PLOS Genetics* 20(11) e1011463 (2025). https://doi.org/10.1371/journal.pgen.1011463.

6. Kunkel et al. Improving polygenic prediction from summary data by learning patterns of effect sharing across multiple phenotypes. *Plos Genetics* 21 (1), e1011519 (2025). https://doi.org/10.1371/journal.pgen.1011519.
