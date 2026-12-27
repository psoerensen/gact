# UK Biobank block LD preparation

See the [LD6–LD10 qualification report](qualification.md) for the source
audit, Pan comparison, numerical specifications and limits on method use.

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

## Verification and paired benchmarks

Run `seal.sh` after the seven conversions. It checks every archive and
product against the recorded SHA-256 digests, requires all autosomes, marks
the derived files read-only and writes a new collection index. Save its
printed digest independently. Do not edit an admitted collection in place.

Submit each driver as a separate Slurm job from the private workspace.
Use one CPU and record source revision, compiler, SDK and resource digests.
Keep the checked inputs and job logs with the results. Only accept output
after successful exit and `sha256sum -c verified` in its job directory.

* `validate.sh` requires `renv` (R prefix) and `sdk` (native prefix with
  sibling rlib). It takes a shared GWAS lock, verifies the frozen 25 and
  100 prefixes, overlays the pinned reader and checks two chromosome slices.
  Include `R/packed_ld.R` alongside the benchmark tree. Score products use
  complete rows per study prefix. The 4 and 6 column subsets are positional.
* `compare.sh` requires `compiler`, `sdk`, `header` (pinned packed header
  directory), `controls` (joint executable with score_likelihood.py in its
  parent), and `regions` (approved chromosome directories). The owner
  fixture contains 16 groups of eight BIM-ordered markers, 503 allele-1
  dosages per marker, 102 score rows and a binary regulatory indicator.
  The first six score rows use original indices 0, 2, 4, 5, 13 and 14.
  The final two contribute only to aggregate sensitivity checks.
* Set `REPLICATES` and `SWEEPS` explicitly for longer simulations. Set
  `ADAPTIVE_ONLY=1`, `renv` and `profile_sdk` for the installed gact
  adaptive model. Use the same input receipts for paired comparisons.

Compare signed Pearson LD, a rounded 503 control, and both EUR panels.
The first four common markers per eligible group enter all models together
only when every minimum eigenvalue is at least 1e-5. Record discarded groups.
For L = Q D Q' and scores Z, the whitened statistic is W'W with
W = D^(-1/2) Q' Z. Compare it with Z' solve(L,Z). Never shift the spectrum
to admit a group. The regional LDSC simulation uses N equal to the marker
count so the slope is on the simulated effect scale. Sparse annotations
and limited LD variation can invalidate this diagnostic as an estimator.

## Qualification limits

In the initial two-chromosome check, the two EUR panels agreed on the
selected common markers. Both 512-marker EUR slices were indefinite.
Packed multiplication reproduced the decoded double reference, but CSR
was faster on separated regional subsets. Short joint chains had frequent
convergence warnings. Longer runs reduced those warnings. Regional LDSC
failed to recover the simulated covariance reliably. These checks support
explicit operator use and sensitivity analysis only. Do not infer that a
specific production sampler, covariance estimator or ranking is qualified.
