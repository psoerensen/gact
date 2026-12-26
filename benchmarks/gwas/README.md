# Bounded GRCh38 research collections

These GenomeDK drivers use the installed gact package, its native import worker and the gbase indexed reader. They are outside the package build. Keep all generated data, manifests, access records and logs in a private workspace. Check the provider terms for each input before use.

## Prepare a new run

Choose a new absolute directory `w` outside the read-only database `db`. Export both variables. Use a GRCh38 database with the 11,968,809-marker backbone, installed liftover and EUR subset CSR. Set `sdk` and `rlib` to compatible read-only native and R installations with indexed gbase support. Activate the R environment first. Record the exact source revision and library hashes.

Copy these drivers into the private workspace. Create `logs`, `reports` and `lib` there with umask 077. Install the pinned gact source from its package root on a compute node using `R CMD INSTALL --library="$w/lib" .`. The library must precede the compatible gbase library. Check the Slurm account, queue, available capacity and other workloads before submission. Run one stage at a time from the workspace. Check exit status and reports between stages.

```sh
sbatch -J gw1-init run.sbatch init
sbatch -J gw1-scan run.sbatch scan
sbatch -J gw1-preview run.sbatch preview
sbatch -J gw1-recover run.sbatch recover
sbatch -J gw1-import25 run.sbatch ingest 25
sbatch -J gw1-qc25 run.sbatch qc 25
python3 report.py 25
python3 review.py 25
```

The optional recovery stage requires the original full files for canonical GWAS9 and GWAS10. It also checks the separate two-column export. External case counts remain separate from the descriptor.

After reviewing the GWAS25 receipt, use the same import, QC, report and review stages with 100. Ingestion accepts only these two targets. Rerun a failed import with unchanged recipes after addressing the recorded issue. gact checks the saved descriptor, input and recipe identity and skips successful columns. Inspect any interrupted transaction and lock owner before retrying. Never infer identity from column position or a local GWAS number across databases. Quiesce readers during append and reopen afterward. Keep the 25-study catalogue and digests for comparison.

## Selection and evidence

The initial index is a provider inventory. The nested manifests filter to both-sex EUR Pan-UKB, N at least 50,000, and at least 1,000 cases and controls with consistent totals for binary traits. Explicit clinical and biomarker priorities precede the remaining ranked candidates. Matching input MD5s collapse within this panel. The separate ancestry tables preserve unselected entries. GWASAll here covers this policy only. Other providers, sex-specific analyses and new sources require separate review. Re-scan legacy recipes that predate low-confidence filtering. Verify accessions and checksums before import.

The Z-only route retains provenance and counts. Use full summaries separately for methods needing per-marker sample sizes, signed effects, SEs or frequencies. Binary balanced effective N is four times the gact case-control information value. Neither replaces per-marker N. Provider beta is not assumed to be a log odds ratio.

QC compares the complete indexed matrix with its FP64 file and its own row map with the known aligned EUR export. The bounded chromosome 1 preview checks ALT orientation, beta/SE and frequencies against the backbone, using controls for binary studies. Frequency differences can reflect reference ancestry. Repeated chromosome 22 and 4,096-row timings include R allocation and result construction. Reported worker times include network and checksum verification together, then native alignment and staging. Mean-based projections omit scheduler delay, retries and publication overhead. The numerical review thresholds are operational screens. They do not establish calibration, sample independence or eligibility for a joint model.

The catalogue maps accessions to one-based matrix columns. The review table adds ICD-10 groupings, shared-control cautions and known cross-release matches. Its follow-up screens use coverage below 70%, fewer than 2,000 cases, Z standard deviation above 2 or median squared Z above 0.91. These are exploratory thresholds. Polygenic signal can elevate Z dispersion. A flag calls for study-specific review, and passing these screens does not clear a trait for inference. Binary studies and quantitative measures from the same cohort can share participants even with different outcome codes.

## Optional gminer compatibility check

After the 100-column receipt, run `sbatch -J gw1-handoff run.sbatch handoff` with gminer 0.1.32 available. The integration probe uses that version's internal directory and study metadata readers. It requires the resolved path, ordered IDs and positive sample sizes to agree with the installed descriptor and manifest. It also checks all matrix registrations with `inventoryDB()`. No model is fitted. This stage is independent of gact installation, acquisition and indexed access.

## Read a panel

```r
g <- readRDS("collection/GAlist_research.rds")
catalogue <- read.delim("reports/catalogue25.tsv", check.names=FALSE)
ids <- catalogue$study_id[catalogue$phenotype %in% c("biomarkers-30780","biomarkers-30760")]
stopifnot(length(ids)==2)
matrix_dir <- file.path(g$dirs[["gstat"]], "matrix")
x <- gact::openMarkerStat(matrix_dir=matrix_dir, memory_mb=1024)
z <- gact::readMarkerStat(x, rows=1:4096, studyID=ids)
mask <- is.finite(z)
gact::closeMarkerStat(x)
```

Use the same descriptor and explicit `matrix_dir` for compatible optional `gminer::gminer()` tasks. Select the matching EUR map in that directory. Supply an independent output directory and task-specific resources. These drivers run no inference. All Pan-UKB traits may share participants and controls. Treat parent diagnoses, related measurements and the same UKB phenotype in a Catalog release as potentially overlapping. The Parkinson's pair is only a replication candidate pending cohort and control checks. Keep incomplete responses masked. Joint analysis requires a justified sampling covariance and aligned LD.
