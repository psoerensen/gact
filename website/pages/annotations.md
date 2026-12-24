Use biological annotations to connect association signals to genes,
regulatory elements, molecular interactions and pathways.

| Resource | What gact can use |
| --- | --- |
| Ensembl and Ensembl Regulation | Gene, transcript and protein identifiers, gene windows and build-specific regulatory coordinates |
| GO, Reactome and MSigDB KEGG | Gene membership and marker sets where supported |
| STRING and STITCH | Protein and chemical interaction sets with score and size filters |
| DGIdb, drug mappings, ATC and DISEASES | Drug-target, drug class and disease-gene groups, including historical local resources |
| GTEx and GWAS Catalog | Tissue eQTL tables and trait-associated variant or gene sets |
| VEP and PubMed | Variant consequences and publication-linked gene mappings where input files are available |

Use the `GAlist` from [Getting started](getting-started.html#open-your-database)
to read gene memberships for pathways.

```r
sets <- gact::getFeatureSets(GAlist, "Pathways")
```

See the references for [marker sets](reference.html#getmarkersets),
[membership matrices](reference.html#designmatrixdb), and
[annotation construction](reference.html#createsetsdb).
