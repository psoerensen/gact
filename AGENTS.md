# AGENTS.md

## Git workflow

Use the primary checkout on `main` unless the user explicitly asks otherwise.
Do not create or switch branches or worktrees, including temporary ones,
without explicit user approval. If the checkout is unexpectedly on another
branch, report its actual name and preserve all edits before resolving it
with the user.

Before changing Git state, check the checkout path, branch and uncommitted
edits. Preserve existing edits. Commit and push only when the user explicitly
requests those actions.

After Git operations, report the actual branch name, whether uncommitted
changes remain, and whether the branch is synchronized with GitHub. Do not
use vague wording such as "your current branch" without naming it. Distinguish
local commits from changes that have been pushed.

## Ecosystem orientation

For cross-repository work, read the optional local
[agent overview](../gfactory/docs/agent-overview.md), then only the relevant
owner contract and current source. It gives ownership, reuse links and current
priorities; this repository retains its own interfaces and build instructions.
If private gfactory is absent, continue with local guidance; do not fetch it or
make builds, tests, runtime, public evidence or website rendering depend on it.
A cross-repository link does not authorize edits in another repository.

## Local responsibility

gact owns R workflows for acquiring, organizing and using genomic association
data and biological annotations. Keep shared numerical/statistical engines in
their owning native libraries. Existing gact analyses remain supported locally;
this ownership guidance does not authorize moving them.

## Local development

Read [README.Rmd](README.Rmd) and [DESCRIPTION](DESCRIPTION). README.md is
rendered from README.Rmd; change the source when editing that description.
For R code, parse changed files first. After an authorized package change,
install into an explicit isolated library with
`R CMD INSTALL --library="<isolated-library>" .`, then run the relevant test
in tests/testthat with that library first in .libPaths() and gact loaded.
Documentation-only edits do not require package compilation or data acquisition.

Check Git status before editing and preserve unrelated work. Do not download
GWAS/reference data, run ingestion campaigns, modify databases, render the
whole website or change dependencies merely to check documentation. Keep data
and credentials out of reports. Commit/push and publication require a request.

## Documentation and capability status

At each implementation milestone, assess documentation impact in the owning sources
(such as README.Rmd and roxygen) and update existing capability/status descriptions
where affected. Keep implementation, validation evidence, qualification scope and
release status distinct. Scientific validation remains workflow- and method-specific;
successful acquisition or integration does not qualify a downstream analysis.
