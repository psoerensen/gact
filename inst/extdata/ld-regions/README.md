# Berisa–Pickrell LD regions

GRCh37 uses the published EUR and ASN (EAS) fourier_ls-all.bed tables from
[ldetect-data](https://bitbucket.org/nygcresearch/ldetect-data/src/ac125e47bf7ff3e90be31f278a7b6a61daaba0dc/).
GRCh38 carries those approximate partitions forward by coordinate lift.
Independence has not been re-estimated or qualified for another population.

## Installation

The GRCh38 marker build (including `gact(task = "build")`) and GRCh38
`downloadDB(GAlist, "1000G")` install these two tables automatically.
For an older writable database, retain the descriptor returned by
`GAlist <- downloadDB(GAlist, "ldetect")`. This uses package data offline.
The complete GRCh38 database still uses the local build route.

`addLDRegions()` checks the assembly and installed files. Registration of
the backbone and matching sparse LD via `prepareLD()` or `addLDPanels()`
prepares native indexes under `marker/ld-index/<key>`. Conventionally
discovered panels are indexed at first export. Each immutable key covers
the assembly, population, normalised intervals, catalog bytes, ordered
rsids and, for panel indexes, the LD marker table. Changing correlation
values alone leaves row alignment unchanged. New studies reuse the same
axes. Existing matrix exports are snapshots. After changing a panel or
axis, export to a fresh directory with `writeMarkerStat()`.

Backbone-only pairs repeat the same zero-based marker row in both fields.
They never stand in for LD. Matrix exports use the existing zero-based
region IDs, pair offsets and (Z row, LD row) pairs in LD order. The separate
LD-to-Z map remains one-based with zero for absent markers. Add one to
native row IDs before indexing R vectors.

## Conversion record

For maintainers only, run `Rscript development/lift-ld-regions.R hg19ToHg38.over.chain.gz`
from the source root with the pinned UCSC chain used by gact
(SHA-256 `5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d`).
The script uses the gact chain reader and the existing marker-position
convention `start <= pos < stop` without a BED coordinate shift.
Each shared cut is lifted once. Multiple hits fail the conversion.
Unique reverse-strand anchors (10 EUR, 4 EAS) use the reverse offset.
Chromosomes 1–22 retain strictly increasing boundaries with no internal
gaps or overlaps. Two exceptions affect each population.

- A chr1 cut was unmapped (EUR 148361253) or mapped off chromosome
  (EAS 142545956). Merge the neighbouring intervals across that cut.
- The terminal chr18 stop 78017158 was unmapped. Use one past the last
  aligned source base 78017154, giving the exclusive target stop 80259272.

## GRCh38 coverage

The aggregate check in `development/check-ld-regions.R` takes the database
root and this directory. It verified all 11,620,156 EUR LD row IDs,
chromosomes and positions against the 11,968,809-marker Z backbone using
the existing one-based binary map. Chromosome prefixes are normalised.
Counts below include all intervals. Quartiles use R's default interpolation.

| Axis | Regions | Covered | Outside | Min | Q1 | Median | Q3 | Max |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| EUR backbone | 1,702 | 11,961,837 | 6,972 | 46 | 5,150.75 | 6,862 | 8,603.75 | 19,000 |
| EAS backbone | 1,444 | 11,961,837 | 6,972 | 376 | 6,310.25 | 8,007.5 | 9,976.25 | 22,624 |
| EUR aligned LD | 1,702 | 11,617,007 | 3,149 | 46 | 5,027 | 6,675.5 | 8,365 | 17,605 |

Markers outside the source spans remain on the backbone and are omitted
from regional pairs. No real EAS panel alignment is claimed. See SHA256SUMS
for the exact input and output file digests.
