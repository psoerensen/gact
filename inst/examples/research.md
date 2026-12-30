# Linked research releases

## Open and inspect

Use a trusted local release directory. Its name is also its release ID.
The default gact task opens this linked release without downloading it.
The single GAlist describes the database. Session handles are rebuilt by
the opener, so a plain readRDS is sufficient only for metadata inspection.

```r
library(gact)
ga <- openResearchDB(file.path(parent, "hsa.grch38.0.0.1.research"))
stopifnot(validateDB(ga)$ok)
summaryDB(ga)
inv <- inventoryDB(ga, counts = FALSE)
inv$studies[, c("study_id", "column", "observed", "missing")]
inv$resources
inv$banks
z <- openMarkerStat(ga, memory_mb = 4096)
tryCatch(readMarkerStat(z, rows = c(2L, 1L),
                       studyID = rev(head(inv$studies$study_id, 2))),
         finally = closeMarkerStat(z))
```

The study ID stays attached to its metadata. Only studies.tsv defines the
physical Z column. A study-level sample size does not establish a per-marker
sample size, sample overlap or compatibility with a given analysis. Reference
allele frequencies describe the panel. They cannot fill missing study AF.

## Register and recover

Use registerResearchDB with trusted aligned reference and collection lists,
named LD panel descriptors, immutable bank directories and named source
digests. The inputs must share the same assembly and ordered marker and
allele table. Register packed chromosomes on the collection with
registerPackedLD first. Original and optional merged indices remain distinct.
Pass extra identifier-only sets only after verifying their namespace and
source release. The optional links require a filesystem supporting symlinks.
Supply alternative panel paths and their original receipts on the reference.
Use checksums = FALSE only after independently checking the exact files.

Registration stages a new sibling directory and publishes by rename. It
refuses replacement. A release must have one writer during publication.
The reference owner retains markers, frequencies, sparse LD, panels, scores,
mappings and regions. The collection owner retains study metadata, QC,
recipes and Z. Packed LD, latent references and native banks can reside
on other immutable paths. Keep input mounts read-only and use separate
writable analysis and annotation directories. Use createDB, downloadDB
and ingestGWAS on a separate writable build for changes to source data.

Back up the entire release, including links, results and annotation
directories, plus every target listed in sources.tsv, resources.tsv,
memberships.tsv and release.json. Preserve source identifiers, original
files where available, checksums, timestamps, package versions and the
native panel offset index. A link or second hard link is not a backup.
Restore onto independent storage at matching absolute mount paths. Verify
the recorded digests, then run openResearchDB with checksums = TRUE,
check bank counts, read a known Z selection and compare panel alleles.
For changed paths or timestamps, verify source digests independently and
re-register from the restored inputs and compatible panel descriptors.
Do not hand-edit saved identities.

## Add an annotation

See [annotation.R](annotation.R) for a runnable example. After loading
gact, source the installed file and call annotation_example(ga, tempfile()).
It writes only to the new workspace. Set the version argument to a source
release or a revision label. Preserve the source file with its SHA256.

* Use a long TSV with id, feature and value. Quantitative values can be
  signed. Binary values must be 0 or 1. For a category use id and value.
  Directed networks use the target identifier as feature and a numeric
  edge weight as value. Both endpoints must belong to the same axis.
* Use rsid only on a unique backbone. CPRA is chr_pos_ea_nea on the
  forward SNP catalogue. For closed one-based intervals use id, chr,
  start and end. Each interval keeps its own column and overlap count.
* Use ensembl for gene, transcript, protein or regulatory IDs. Use
  reactome for pathway, go for ontology and drug for the local drug map.
  Exact IDs retain versions. For another namespace supply an ordered
  axis explicitly and retain its crosswalk separately. Custom axes have
  no implicit projection. Duplicate cells, unknown IDs and incompatible
  alleles fail the import. Resolve them in a versioned source revision.
* The default requires every pair on the declared rows and features.
  Explicit coverage = "zero" treats unlisted pairs within these rows as
  known zeros. Unlisted rows remain outside coverage. Include explicit
  zero records to declare covered rows with no positive memberships.
* Molecular input uses marker, id, state, ea, nea, beta and se, optionally
  z, n and af. Use NA for unreported fields and pass an entities table as
  specified by prepareMolecularDB. State is authoritative. Missing,
  omitted, untested and unknown are distinct. A swap reverses signed
  effects and complements AF. Each assay and tissue needs its own entity
  ID. No strand inference or liftover is performed.
* annotationLinks returns source positions and reusable marker-set
  positions, retaining all gene relationships. For molecular data the
  source positions index entities. Unmapped links remain NA. Use the
  indicated bank with readMembershipDB. The fallback indexes the named
  legacy set list. Positional links carry no functional or causal claim.

Version directories contain JSON, one-based TSV mapping tables and native
bank slots. Physical CSC offsets are zero-based uint64, row indices are
zero-based int32 and values are FP64 little-endian. Existing trusted RDS
metadata remains necessary for the R bank readers. No dense entity by
feature grid is built. Input rows and sparse slots must fit the configured
budget plus mapping and metadata overhead. Partition large sources by
independent feature or assay groups with distinct names.

Use inventoryDB(ga, counts = FALSE)$annotation_versions for local versions
and $registered for active handles. Re-ingesting identical input reuses
the version directory. Use a new version for changed data or policy.
Opening a research database loads single versions from its annotations
directory. For multiple versions or external directories, call
registerAnnotationDB(ga, directory) and retain the returned list.
Failed preparations remain outside the visible registry. Preserve the
last accepted version and recheck hashes before recovering interrupted work.
