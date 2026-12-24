# Future development

Extend gact's own data and analysis infrastructure in stages. Retain the
current database format and analysis interfaces during the transition.

| Area | Existing capability | Next development step |
| --- | --- | --- |
| Unified database management | Version registry, descriptor checks, study journal, provider receipts and staged reference builds | Specify a portable versioned descriptor with root-relative internal paths, explicit external resources and a migration tool. Add per-resource verification and recovery reporting. |
| Searchable GWAS catalogue | Provider scans, verified recipe index, inventory and Shiny browsing | Define stable accession, ancestry, file identity, trait and build fields. Index searchable metadata without opening the study matrix. Support resumable review and replacement history. |
| Versioned biological catalogue | Build-aware source readers and RDS memberships | Define source releases, licences, checksums, identifiers, compatibility, evidence and retrieval dates. Register local and published resources through the same metadata contract. |
| Sparse and weighted features | Dense binary membership and compact index lists | Add interchangeable sparse binary, continuous and weighted matrix representations with stable row and column identities. Benchmark materialization, projection and retrieval with known reference matrices. |
| Multilayer biological annotations | Gene, transcript, protein, regulatory, pathway, eQTL and interaction sources | Model variant–gene–protein–pathway relationships with evidence, direction, assembly and tissue context. Test many-to-many mappings and how evidence is propagated. |
| QTL, tissue and cell-type context | Tissue-level GTEx eQTL support and regulatory features | Add source-specific eQTL, sQTL, pQTL and regulatory adapters, retaining phenotype definitions, ascertainment and mapping uncertainty. Use tissue and cell-type identifiers with versioned crosswalks. |
| Drug-target and disease information | Drug, ATC, interaction and disease sets | Preserve effect direction, evidence class, drug and target identifiers, and provenance. Distinguish a reported interaction from a prioritisation result. |
| Multivariate genomic analysis | Study Z matrices, aligned LD, pathway and scoring examples | Define validated inputs for multi-trait models with trait order, ancestry, missingness, sample overlap, reference identity and uncertainty. Compare results with established analyses before extending functionality. |
| Biological prioritisation | Gene statistics, enrichment, network memberships and gene ranking examples | Establish reproducible ranking baselines, held-out evaluations and sensitivity to data sources. Record the evidence that supports each interpretation. |
| Reproducible workflows | Recipes, input checksums, output manifests and tutorials | Design a versioned analysis dataset manifest with build, study and reference identities, annotation releases, selection, parameters, software versions and expected artefacts. Validate it with a synthetic end-to-end example before introducing new analysis methods. |

Start with descriptor portability and the study catalogue. Use these
identities in the versioned annotation catalogue and sparse feature design.
Advance each scientific application with its own acceptance and numerical
evidence.
