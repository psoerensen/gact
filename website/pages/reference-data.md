Use a reference that matches your study's genome build, ancestry and effect
alleles. Start with a prepared panel when one meets those requirements.
Use the `GAlist` from [Getting started](getting-started.html#open-your-database).

## Install prepared NYGC genotype panels

For GRCh38, install the prepared AFR, AMR, EAS, EUR and SAS panels.

```r
GAlist <- gact::downloadDB(GAlist, what = "1000G")
```

The five GRCh38 archives total about 1.58 GB before extraction. Reserve
additional space for the extracted panels, the marker catalog and LD files.
[Published panel sizes and provenance](https://doi.org/10.5281/zenodo.24292610)

The GRCh37 database also supports bundled EUR and EAS LD regions.
[1000 Genomes panel tutorial](../Document/Process_1000G.html)

## Prepare LD and score references

With an aligned panel installed, prepare sparse LD and LD scores for the
ancestry you need.

```r
GAlist <- gact::prepareLD(GAlist, ancestry = "EUR")
```

The published gbase 0.1.14 release supports genetic-distance windows and
mapped reference readers. For large panels the mapped reader keeps BIM and
FAM metadata on disk. [Install gbase for LD preparation](reference.html#install_gsuite)

See the references for [LD preparation](reference.html#prepareld),
[HapMap3 regression scores](reference.html#prepareldsc) and
[reading LD scores](reference.html#getldscores).

## Liftover

Use a verified GRCh37-to-GRCh38 map when importing across assemblies.
See how to [build the map](reference.html#buildliftovermap) or
[install a prepared archive](reference.html#downloaddb).

## Rebuild the GRCh38 marker backbone from IGSR inputs

Use [prepared autosome tables](reference.html#buildmarkerdb) to build the
marker database. See [IGSR marker preparation](reference.html#prepareigsrmarkers)
to create those tables.

## Package and reuse the GRCh38 reference

[Package prepared tables and gnomAD lookups](reference.html#packagereference)
with their checksums for reuse.

## Rebuild NYGC 30× GRCh38 genotype panels from VCFs

See [NYGC panel construction](reference.html#buildnygcgenotypes) and
[chromosome-level preparation](reference.html#preparenygcgenotypes).
