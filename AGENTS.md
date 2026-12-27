# AGENTS.md

## Git workflow

Use the primary `main` checkout. Check path, branch, HEAD, index and
worktree before Git changes. Report an unexpected branch and preserve all
edits. Branch or worktree creation and switching, commits and pushes require
explicit approval. After Git operations, report the branch, remaining edits
and synchronization with GitHub.

## Ecosystem development preflight

Before substantial development, even within this checkout, follow the
[Gfactory task preflight](../gfactory/docs/task-preflight.md) and
[agent overview](../gfactory/docs/agent-overview.md). Use the Codex hook's context
when available or run `node ../gfactory/tools/reuse-preflight.cjs "task description"`
from this root. Before editing, record the prior research and maintained
implementation checked, the reuse decision, compatible downstream callers,
and a bounded check through the normal entry point. Read the applicable
`AGENTS.md` before editing each affected repository. Keep simple local tasks
local. Discovery does not expand edit authorization.

Before substantial development, decompose the task into mathematical and
computational operations. Search the capability inventory, historical research
and benchmarks. Verify source and installed execution paths. Reuse or extend
qualified components, record decisions and justify duplication or dependencies.
Compare with existing implementations and independent numerical references.
Preserve negative results, verify all compatible consumers and update the
inventory when capabilities change.

Read the relevant owner contract and current source. Keep
private coordination material out of builds, tests, runtime, public evidence
and website rendering.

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

## Research priorities

Before substantial methodological work consult the Gfactory master research
roadmap (gfactory/docs/research-roadmap.md). Check the active priority,
evidence, dependencies and remaining objectives. Reuse ecosystem capabilities.
Keep one primary investigation. Parallel work is limited to compatible subtasks
or independent maintenance. Preserve ongoing work, history and replay evidence.
Log ideas in the backlog. Evaluate and close the priority before advancing.
Use main by default. Additional branches or worktrees require explicit approval.
Make coherent commits and pushes at verified milestones when authorized.
Keep gact independent and preserve the gminer coordinator and drones.
Unrelated development continues under local rules.
