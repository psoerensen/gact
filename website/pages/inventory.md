Browse versioned public records. Search any column, select a heading to sort,
or download a complete CSV. A dash indicates missing or unmeasured metadata.

- **Available** records a file or panel offered by the named release.
- **Registered** identifies a source and checksum recorded by gact.
- **Upstream resource** requires the provider's data and preparation step.
- The [local inventory](database.html#inspect-available-resources) reports
  **installed** files and **prepared** recipes or LD resources for your own
  descriptor. Future research directions are described in [Statistical analyses](analyses.html#research-directions).

## Scope and provenance

The GRCh37 study inventory records study-level numbers from its published
release. Ancestry appears when the filename identifies it. The GRCh38 panel
counts come from the NYGC release table. Panel sizes describe the released
panels, and matched LD uses the study-specific marker selection. The Pan-UKB
counts are the recorded common-marker `M_5_50` values before alignment.
The annotation
inventory lists archive members and directly counted objects where measured.
An annotation bundle can contain files for both genome builds.

[GRCh37 study metadata](https://doi.org/10.5281/zenodo.10462496) ·
[GRCh38 reference panels](https://doi.org/10.5281/zenodo.24292610) ·
[GRCh37 marker and LD tables](https://doi.org/10.5281/zenodo.10467174) ·
[Annotation archive](https://doi.org/10.5281/zenodo.14238575) ·
[Pan-UKB LD documentation](https://pan.ukbb.broadinstitute.org/docs/ld/index.html) ·
[GTEx data releases](https://gtexportal.org/home/downloads/adult-gtex/bulk_tissue_expression)

To export a local snapshot with one CSV per table, run `website/export-inventory.R`
from this checkout with an authorized descriptor and an output directory.
Review study metadata and licences before sharing a local inventory.
