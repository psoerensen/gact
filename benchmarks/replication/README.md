# External replication collection v1

These research drivers live outside the gact package build. Keep raw and
aligned data, recipes, descriptors, QC exports and matrix files inside the
private workspace. Use only under the provider terms. Do not copy a study ID
between databases. Resolve (collection version, accession) first.

## Reuse and scope

The existing GWAS research collection, gact scanGWAS and ingestGWAS code,
native worker, transaction registry, gbase indexed reader and the T2 and K
marker contracts were checked before implementation. This reuses the
benchmarks/gwas isolated descriptor pattern, with full statistics retained.
No alternate harmoniser, scanner, model fit or LD implementation is needed.
The bounded downstream check reads both K axes through readMarkerStat and
runs the existing T2 gcorr binary against frozen discovery columns. The
gmat, gbits, gbayes and gminer consumers retain their own certified operator,
index and posterior contracts. No K ranks are inputs here.

## Private GenomeDK replay

Use the compatible read-only R libraries and T2 installation named in
run.sbatch. Review the Slurm account, capacity, source terms, frozen axis
hashes and eligibility first. Copy these drivers to a fresh directory made
with mktemp -d /faststorage/project/gactcore/replication-v1.XXXXXXXX.
Run from there with umask 077. Each command below is a separate stage.
Wait for completion, review every report and resolve failures before
continuing. The two Catalog metadata exports change over time. Prefer the
recorded metadata snapshot for reproduction. A changed input, cohort
composition or checksum needs a separate review and collection version.

```bash
mkdir logs
sbatch --wait -J r-audit run.sbatch audit
sbatch --wait -J r-init run.sbatch init
sbatch --wait -J r-scan run.sbatch scan 90002232 90002244 002222 002216 000758 000759 000568
sbatch --wait -J r-bpscan run.sbatch scan 90992861 90992865
sha256sum pairs.tsv protocol.md collection/recipes/recipes.tsv > criteria.sha256
sbatch --wait -J r-bp run.sbatch import 90992861 90992865
sbatch --wait -J r-lipid run.sbatch import 002222 002216
sbatch --wait -J r-magic run.sbatch import 90002232 90002244
sbatch --wait -J r-early run.sbatch import 000759 000758 000568
sbatch --wait -J r-verify run.sbatch verify
# Set v to verify- followed by the successful verification job ID.
sbatch --wait -J r-orient orientation.sbatch "$v"
# After successful QC and orientation, use their numeric job IDs.
sbatch --wait -J r-seal seal.sbatch "$verify_id" "$orientation_id"
```

The audit checks every JSON against its index and reports all non-Pan
entries for human review. See the [cohort audit](cohorts.md),
[eligibility](eligibility.tsv) and the
[locked design](protocol.md). The curl cache resumes interrupted public
transfers. Only complete MD5-verified inputs go to the installed gact
importer. Never reuse an incomplete cache across different source hashes.
The importer handles registered studies on restart. Review the per-study
QC JSON, scan reports and warnings. An unused INFO column is not an
applied filter. The coverage and study-type arguments document external
review of Catalog metadata. They do not prove sample independence.

For older Catalog submissions with an empty file type, scanGWAS can
produce a source label ending in a space. The manifest reader trims it
before its exact equality check. The replay makes a separate per-accession
copy under collection/reviewed, removes just that trailing space, and
verifies parsed equality of every other field. Preserve both sets of
recipes. The stored source pins also check the provider name of each
file, MD5, accession and Catalog study N before importing.

Both the QC summary and orientation report must be retained. Use
[Catalog code definitions](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/)
for the provider step. Restrict exact directional comparisons to finite
effects with positive SE, non-palindromic alleles, codes 10 through 13
and verified sign and allele parity. Do not equate coordinate differences
with liftover success. The legacy harmonised format does not supply a
conversion-method column. Do not invert the modern SSF beta twice.
The 40 and 160 chi-square caps are secondary diagnostics added after
the initial BP review. The cap of 80 remains the primary rule.

The seal verifies receipts and count consistency and makes only the new
local data and evidence files read-only. It deliberately does not follow
marker symlinks. Check sealed.sha256 and the nested receipts on access.
The seal preserves failures of scientific gates. It does not release a
study for fitting or confirmatory replication. Start a different directory
for any subsequent version.

## Bounded indexed access

Use a completed verification directory as the first argument to this example.
Read its approved hashes and the decision table first. Local GWAS1 in this
collection is unrelated to GWAS1 in the discovery database.

```r
library(gact)
library(data.table)
v <- commandArgs(TRUE)[1]
stopifnot(file.exists(file.path(v,"complete")))
q <- fread(file.path(v,"qc.tsv"))
a <- fread(file.path(v,"axis22.tsv"))
id <- q[accession=="GCST90992861",study_id]
stopifnot(length(id)==1L)
m <- openMarkerStat(matrix_dir="collection/gstat/matrix",memory_mb=4096)
z <- readMarkerStat(m,rows=head(a$matrix1,4096),studyID=id)
stopifnot(nrow(z)==4096,identical(colnames(z),id))
closeMarkerStat(m)
```

The completion file certifies inventory coverage only. Review flags and
cohort decisions are separate. The mask is is.finite(z), with no imputation.
Aligned study files in GAlist_replication.rds use chr, pos, ea, nea, b, seb,
eaf, n and p for the backbone orientation. The original columns retain
their provider semantics. Missing variant N or frequency remains missing.
