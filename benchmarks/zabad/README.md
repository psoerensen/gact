# UK Biobank block LD preparation

Source: Zabad et al., [Zenodo 14614207](https://doi.org/10.5281/zenodo.14614207), CC BY 4.0. Cite the [associated paper](https://doi.org/10.1016/j.ajhg.2025.05.002).
The conversion selects markers, lifts coordinates, orients dosage and repacks signed correlations. Preserve the source archives and citation with derived resources.

Use a private, versioned workspace outside all existing databases. Export absolute paths
`w` (workspace), `drivers` (this directory from a pinned gact revision),
`db` (read-only GRCh38 database) and `g` (GWAS research workspace).
Use the standard Slurm allocation and log each step separately. Run
`bash "$drivers/acquire.sh" small` and `bash "$drivers/acquire.sh" large`.
The large download resumes via verified byte ranges. Only the complete
published MD5 admits an archive. If checksum validation fails, quarantine the
partial file and its range receipts together before retrying.

After verification, run `bash "$drivers/prepare.sh" EUR AFR AMR EAS CSA MID`
and then `bash "$drivers/prepare.sh" EUR_18m_variants`. The one-time
converter uses Python 3.9+, NumPy and numcodecs (tested with 0.16.3) to
decompress Zarr v2. Point `python` to that interpreter. No Python dependency
is added to the package. Run one writer and keep inputs immutable. Existing
chromosome receipts are checked on restart. Use a new workspace for any
change to source, backbone, policy or algorithm.

The projection joins GRCh37 position, ref and alt to verified gact liftover
shards and checks rsID, target position and alleles against the GWAS matrix.
Unresolved, duplicated, palindromic, non-SNV and discordant IDs are excluded.
Reverse-complementing a strand preserves dosage. Swapping the counted allele
changes its sign. The aligned code is the original code times both signs.

Each chromosome contains one-based source indices and GWAS rows, a block
table with original GRCh37 bounds and zero-based byte offsets, and strict
upper row-major INT8 values with implicit unit diagonal. Decode with q/127.
Marker order follows the original blocks and can differ from GRCh38 coordinate
order. Use the actual marker map. Cross-block values are structural zeros.
Neither positive definiteness nor unquantised LD is implied. Preserve the
per-file sample size separately from the Zenodo description. The EUR panel
is drawn from UK Biobank and can overlap Pan-UKB summary studies.

Use `x <- registerPackedLD(x, directory)` on a GRCh38 descriptor with
the corresponding marker matrix. Call `readPackedLD(x, "EUR", 22, block=1)`
or select `rsids` or a closed `region`. Read GWAS statistics on the returned
`gwas_rows` in order. The dense result is bounded by the requested budget.
