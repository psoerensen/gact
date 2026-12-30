# Linked development releases

For regular use see the [standard installation guide](installation.md).
The following instructions describe the retained linked environment.

## Open and inspect

On GenomeDK in an allocated Bash shell or Slurm script, start from the
project root and run `source software/research-1/activate.sh`.
Start R with `Rscript --vanilla` for batch work or `R --vanilla` interactively.
Set `parent <- dirname(Sys.getenv("RESEARCH_DB"))` in the example below.
The equivalent `gact(version = basename(db), dbdir = dirname(db))` with
`db <- Sys.getenv("RESEARCH_DB")` also opens the release. A linked version
cannot bootstrap an empty directory. Check `ga$dirs`, `ga$latent` and
`ga$gtex$directory` for resolved locations before any migration.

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

## Scientific study discovery

When the release includes science/v1, use the joined inventory. The following
example selects European lipid studies and reads a registered effect subset.

```r
ids <- subset(inv$groups, group == "lipid_pair")$study_id
subset(inv$studies, study_id %in% ids & ancestry == "EUR" &
       cohort == "UK_Biobank" & grepl("LDL|HDL", description),
       select = c(study_id, description, category, sample_size, effective_n,
                  observed, missing, provider_qc))
subset(inv$relationships, study_id %in% ids & related_id %in% ids)
subset(inv$availability, study_id %in% ids)
subset(inv$group_coverage, group == "lipid_pair")
head(inv$region_coverage)
available <- subset(inv$fields, field == "beta")$study_id
if (length(available)) {
  b <- openMarkerStat(ga, field = "beta", memory_mb = 4096)
  tryCatch(readMarkerStat(b, rows = 1:10, studyID = available),
           finally = closeMarkerStat(b))
}
```

Provider categories and inferred groups can overlap. Check the source scale,
allele, QC flags and field-specific mask before combining studies. A provider
header establishes the schema only. Conditional overlap bounds and independent
missingness scenarios cannot establish sampling covariance. A complete LD
interval can still contain unavailable observations.

For new studies, scan and inspect inputs with scanGWAS and inspectGWAS.
Use getGWAS for required downloads, ingestGWAS or ingestStatDB for the
appropriate input format and writeMarkerStat in a writable collection.
Keep existing IDs and column order when producing a combined matrix. Check
the new study axis and publish a new linked release with registerResearchDB,
reusing unchanged aligned panels and banks. A combined Z file needs a new
matrix generation. Never append to the published binary.

For fields on existing studies, stage a separate science/v1 directory in a
fresh release. Bind axis.tsv to the SHA-256 digests of markers.tsv, studies.tsv,
GWAS_information.csv and the registered Z binary. Join metadata by ID and
confirm accession and column. Each field.f64.bin contains little-endian
doubles in backbone order, one contiguous vector per contributing study.
Record one-based columns within field, counts and source evidence in fields.tsv.
Store missing cells as NA. Check coordinates, both alleles and source values
against the registered axis before publication. Include availability, groups,
relationships, coverage and regions TSVs. List payload filenames and SHA-256
in checksums.tsv and store its SHA-256 in seal. Verify in staging, publish
the directory by rename on the same filesystem and retain its seal externally.
This operator preparation step reuses the Z matrix unchanged.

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

## Adult GTEx v10 on GRCh38

Use the [executable example](gtex.R) with an open research database.
The default legacy getGTX call still selects V8. Use explicit V10 for new
resources. The GRCh37 legacy bundle and V7/V8 readers remain separate.
This pinned snapshot can differ from current Portal data. Follow the
[GTEx Portal data licence](https://gtexportal.org/home/license), acknowledge
the Portal with the retrieval date, avoid implying endorsement and disclose
the snapshot version when redistributing. See the [Portal file list](https://www.gtexportal.org/home/downloads/adult-gtex/)
and [cis-QTL field definitions](https://storage.googleapis.com/adult-gtex/bulk-qtl/v10/single-tissue-cis-qtl/README_eQTL_v10.txt).

Use downloadDB with what = "gtex", release = "v10". The optional resources
vector selects public files only. The eQTL archive includes all eGene tests.
Preparation requires all eight sources, Matrix and nanoparquet. The two
gzip-compressed tar archives contain text lead tables and Parquet pairs.
Tissue selection in prepareGTEx subsets the extracted QTL files before
indexing. A prepared version is immutable. Use a separate research root
for a different subset. Reserve room for the original downloads, extraction,
row indices and banks. The native reference dictionary spans the variant
lookup, while the largest individual tissue and marker membership design
must fit in memory. Keep gtex/v10/source and gtex/v10/prepared together.
The latter appears by atomic rename. Reopen with checksums = TRUE for a
full audit. Ordinary opens check file presence and membership integrity.
getGTX checks the selected source and row index before reading.

Inspect inventoryDB(ga, counts = FALSE)$gtex. The sources table provides
URLs, file sizes, retrieval times, SHA256 and available MD5 values. Cloud
object MD5s are upstream. The supplemental UCSC MD5 was measured on the
download. The JSON tissue API is a dated snapshot. The tissue table joins
exact Portal IDs to GCT column names and archive labels. An unmatched label
has unknown counts. RNA and eQTL cohort sizes are distinct and neither
automatically supplies the per-association N.

* Use resource = "variants" with a one-based partition. Source IDs encode
  chr, position, REF, ALT and b38. Native matching uses chromosome, position,
  ALT and REF in gact order. Only unambiguous forward SNPs qualify. A
  conflicting REF at an existing coordinate stays unresolved, including
  reversed pairs. No rsID rescue or strand inference. Positive alignment
  codes in the files are one-based marker rows. The inventory labels the
  negative codes. Original IDs retain alleles even for unsupported records.
* GTEx's collapsed GENCODE 39 GTF uses gene IDs in transcript fields.
  The [UCSC GENCODE 39 attributes](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeAttrsV39.txt.gz)
  supply transcript metadata separately. Use genes, transcripts and links.
  Exact IDs take priority. Otherwise only unique stable IDs after removing
  a terminal numeric version qualify. Suffixes such as PAR_Y remain distinct.
  Stable linkage establishes identity at the locus level only. It does not
  certify identical transcript models. Unmatched IDs are not classified as
  retired without authoritative history.
* GTEx10_TPM holds RNA-SeQC 2.4.2 median TPM for mapped genes. A measured
  zero is retained logically. Uncovered genes cannot be read as zeros.
  Use annotationLinks for available Genesplus positions. The original GCT
  retains unmapped rows. No abundance threshold or positional expansion
  is applied.
* eGenes returns every tested lead. significant_eGenes uses qval <= 0.05.
  The quantitative qvalue view uses the stored gene positions and returns
  NA where unavailable. Interpret GTEx10_eGene only with GTEx10_tested.
  The latter marks mapped tests with a reported q-value. GTExV10 in
  getFeatureSets and getMarkerSets gives lead-based views. The marker
  helper retains its own strict threshold.
* Select one tissue for eQTL or sQTL. Source columns remain in file order
  with aligned gene and marker positions. Group by gene_position for gene
  evidence and retain phenotype_id for splice events. GTEx10_eQTL and
  GTEx10_sQTL use readMembershipDB on the marker axis. A one means at least
  one reported significant pair. A zero describes no such reported pair.
  Missing, untested and omitted effects cannot be separated from these
  tables alone. Do not assign them zero effects or use this selection as
  a complete likelihood. Neither proximity, significance nor tissue identity
  establishes a causal mechanism. No molecular or fine-mapping bank is
  implied by these annotations.
