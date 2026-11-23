# C++ GWAS harmonization worker

This archived standalone worker staged the summary-statistics table and QC JSON for the Pan-UK Biobank `final_hg38` GenomeDK comparison below. The benchmark used Linux, C++17 and zlib.

The historical profile writes catalogue effect-allele frequency (`eaf`) when the study has no frequency column. Current gact preserves a missing study frequency in this case, a change introduced in `9296b46`. Use the package ingestion interface for current studies.

To reproduce the synthetic comparison, install gact revision `49a59f8321a2410bc0ab9863ee0cae17569b3471` in a separate R library, put that library first in `R_LIBS_USER`, then run `Rscript --vanilla synthetic.R ./worker` from this directory. The fixture retained six of twenty rows. All 18 fields and the QC counts matched that revision, including when the source row order was reversed. Against `9296b46`, the other 17 fields and all QC counts matched. All six historical catalogue frequencies differed from the missing study values.

`prepare.R` matches the pending manifest rows to the original inspection recipes and approved format profiles. It checks study identity, genome build, header, column mappings, validation status, effect and p-value scales, and strand. It translates the verified JSON mapping into a small TSV contract for the native worker. The runner checks the compressed input against the manifest MD5 before processing. Neither recipe preparation nor native processing loads a `GAlist` descriptor.

The worker builds a read-only memory-mapped index from the marker catalog and its CPRA keys. It streams the study gzip, matches numeric chromosome-position-allele keys in both orientations, and keeps the winning record for each catalog marker. Identical estimates prefer the catalog orientation and use the raw columns to resolve ties. Conflicting estimates remove every record for the marker. The output follows catalog order and preserves all source columns, including the original effect, alleles, and study sample-size column. The aligned estimate and alleles appear in the canonical columns. The recipe omits canonical per-variant `n`.

```sh
g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic -Werror worker.cpp -lz -o worker
./worker index markers.txt.gz cpra.txt.gz markers.index
md5sum --check input.md5
./worker process markers.index recipe.tsv study.tsv.gz staged.txt.gz > staged.qc.json
```

The worker supports the approved Pan-UK Biobank profile with signed beta, ordinary p-values, catalog EAF, and unknown strand. An unexpected recipe or source header stops processing. The scratch runner keeps the verified recipe, output checksums, and QC beside each study. It omits database publication.

## GenomeDK comparison

Run `run-genomedk.sh` with a phase and scratch directory. Submit `prepare` once, then `run` as an array over tasks 1–20. Submit `archive` to prepare three recipes for previously imported studies and `compare` as an array over those three tasks. Run `summary` after both arrays. All writes go to scratch.

The pending study checks reconcile the QC counters and verify the compressed output header and row count. For the three previously imported studies, the comparison streams the existing R outputs and QC sidecars and checks every retained row across all 18 columns. Numeric columns use a relative tolerance of `1e-14` for decimal round trips. No fresh full-study reads through R are needed. The small synthetic checks use the R QC implementation to test orientation, raw values, invalid estimates, unexpected recipes, row order, duplicate estimates, and multiallelic sites.

The earlier canonical-only prototype processed two 29-million-row Pan-UK Biobank studies in about 61 seconds and 0.98 GiB RSS each. The full R manifest import took 788 seconds and 16.87 GiB for one of those studies, including extra output columns and publication. Use the new scratch comparison for the full-output processing comparison.

The full-output run on GenomeDK verified all 20 pending studies. It retained 184,092,913 of 579,078,193 input rows, with 237,777 retained allele flips. Native processing used one CPU per study, with a median time of 99 seconds and a maximum RSS of 2.03 GiB. The comparison matched all 18 columns and all QC counters across 28,006,026 rows from stored studies `GWAS3`, `GWAS10`, and `GWAS51`. The native run, comparison, and summary used Slurm jobs `8680881`, `8680882`, and `8680883` respectively.
