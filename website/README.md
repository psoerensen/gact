# Maintain the gact website

The GitHub Pages snapshot has its homepage at `index.html`. The guide pages
are generated from `website/home.html`, `website/pages/`, the public R
exports and their help topics. Existing tutorial URLs are preserved under
`Document/`. The assistant remains at `help.html`.

From the repository root, run these commands with the Pandoc version in
`website/pandoc-version.txt`. Set `RSTUDIO_PANDOC` to that executable's
directory, or put it first on PATH. The Python builder also accepts
`--pandoc`. The R renderer needs `rmarkdown` and `knitr`.

```sh
Rscript website/render-tutorials.R
python assistant/build.py
python website/build.py
python assistant/build.py --check
python website/build.py --check
python -m unittest discover -s website
```

Pass one or more Rmd paths to render selected tutorials. The online examples
are displayed without executing data acquisition or analysis. Tutorials with
recorded result tables read their checked-in evidence. To regenerate the
same HTML bytes, use the same Pandoc, rmarkdown, knitr and highlight library
versions. Both renderers and CI read the Pandoc pin. The guide generator
validates its own HTML and CSV snapshots and checks relative links and
fragments across the maintained pages.

The public inventories use the release metadata and file fingerprints under
`website/data/sources/`. The builder runs offline. To refresh the small
inputs from the same public versions, run `python website/fetch-snapshot.py`.
To reproduce the seven annotation counts, pass `--annotation-scratch` with
an output directory outside the site and run `Rscript website/measure-annotation-snapshot.R`
with that directory. The refresh uses bounded range reads and verifies the
ZIP member checksums. The site stores counts and fingerprints only.

To export a database you are authorized to inspect, run
`Rscript website/export-inventory.R GAlist.rds output-directory`. Keep that
directory outside the site and review the exported metadata before sharing.

Start examples with the common call and reuse `GAlist` from Getting started.
Link to the owning function reference for optional arguments. Keep settings
that define a recorded comparison with its reproduction material.

Open the generated `index.html` in a browser to review the local site.
Review the content and links before any separate publication step.
