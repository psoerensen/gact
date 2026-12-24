# Maintain the gact website

The GitHub Pages snapshot has its homepage at `index.html`. The guide pages
are generated from `website/home.html`, `website/pages/`, the public R
exports and their help topics. Existing tutorial URLs are preserved under
`Document/`. The assistant remains at `help.html`.

From the repository root, run these commands with Pandoc available on PATH.
The R renderer also needs `rmarkdown` and `knitr`.

```sh
Rscript website/render-tutorials.R
python assistant/build.py
python website/build.py
python assistant/build.py --check
python website/build.py --check
```

Pass one or more Rmd paths to render selected tutorials. The online examples
are displayed without executing data acquisition or analysis. Tutorials with
recorded result tables read their checked-in evidence. To regenerate the
same HTML bytes, use the same Pandoc, rmarkdown, knitr and highlight library
versions. The guide generator checks its own HTML for drift and validates
relative links and fragments across the maintained pages.

Start examples with the common call and reuse `GAlist` from Getting started.
Link to the owning function reference for optional arguments. Keep settings
that define a recorded comparison with its reproduction material.

Open the generated `index.html` in a browser to review the local site.
Review the content and links before any separate publication step.
