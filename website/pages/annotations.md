Use biological annotations to connect association signals to genes,
regulatory elements, molecular interactions and pathways.

Start with the genome build and identifier namespace in your database. The
same gene can have marker memberships, pathway memberships and external
interaction records with different evidence.

| Resource | What gact can use |
| --- | --- |
| Ensembl and Ensembl Regulation | Gene, transcript and protein identifiers, gene windows and build-specific regulatory coordinates |
| GO, Reactome and MSigDB KEGG | Gene membership and marker sets where supported |
| STRING and STITCH | Protein and chemical interaction sets with score and size filters |
| DGIdb, drug mappings, ATC and DISEASES | Drug-target, drug class and disease-gene groups, including historical local resources |
| GTEx and GWAS Catalog | Tissue eQTL tables and trait-associated variant or gene sets |
| VEP and PubMed | Variant consequences and publication-linked gene mappings where input files are available |

## Inspect annotation coverage

The public bundle includes separate coordinate tables for 19,825 GRCh37
genes and 18,279 GRCh38 genes. Its Reactome membership object contains 2,200
pathway entries and 316,486 memberships after within-pathway deduplication.
Counts depend on the released object and differ from the subsets used in
specific analyses. [Annotation inventory](inventory.html#annotations)

Use the local inventory to check which layers are installed and counted for
your descriptor. [Inspect local resources](database.html#inspect-available-resources)

Use the `GAlist` from [Getting started](getting-started.html#open-your-database)
to read gene memberships for pathways.

```r
sets <- gact::getFeatureSets(GAlist, "Pathways")
```

See the references for [marker sets](reference.html#getmarkersets),
[membership matrices](reference.html#designmatrixdb), and
[annotation construction](reference.html#createsetsdb).

## Interpret candidate genes and targets

Gene windows and regulatory overlaps identify candidates through their genomic
coordinates. eQTL and molecular interactions supply complementary evidence.
Pathway tests and gene-ranking models can prioritise sets for follow-up. Record
the release and tissue, reference ancestry, and evidence used to assess a
specific gene or potential target. [Statistical workflows](analyses.html)
