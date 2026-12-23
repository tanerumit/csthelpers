# Live repository-readiness checklist

Scope: single-agent R package development, with Claude, Codex, and Copilot activation inspected.
Verdict: **ready with limits**. Clean integration is pending the existing radial-plot test failures.

Follow `project-system`'s `references/repo-readiness.md` inspection procedure. Update this list in place
as work proceeds. `[x]` with strikethrough means the named check or repair is complete; inspection
completion does not imply that its findings have been repaired. Reopen checks when relevant inputs change.

## Inspection

### Baseline and authority

- [x] ~~Establish the intended workload, runtimes, and concurrency assumptions.~~
  One writing agent in the primary checkout; concurrent writers require separate worktrees.
- [x] ~~Read applicable instructions and compare the live scaffold where relevant.~~
  Repository rules take precedence; optional scaffold features are assessed by need.
- [x] ~~Inventory setup files, link targets, and inspection limits.~~
  External runtime enforcement and fresh-session discovery remain unverified.

### Instructions and ownership

- [x] ~~Check instruction discovery, precedence, contradictions, references, and loading size.~~
  `AGENTS.md` is canonical; `CLAUDE.md` imports it. It was 100 lines at the initial inspection.
- [x] ~~Distinguish authored configuration, projections, links, and machine-local settings.~~
  The manifest is tracked; generated profiles are ignored; all 16 shared skill targets are tracked
  in their canonical infrastructure repository.
- [x] ~~Confirm protected inputs, generated files, public interfaces, checks, and side-effect boundaries.~~
  `AGENTS.md` covers reference data, generated documentation, API preservation, checks, and linked skills.

### Roles, skills, and activation

- [x] ~~Compare intended work with role/skill selection and inspect registrations and profiles.~~
  Four roles are registered; profiles parse; project-scoped status reports zero failures.
- [x] ~~Distinguish explicit activation, promoting bindings, and conditional bindings.~~
  Conditional skill routes resolve without activating the entire inventory.
- [x] ~~Trace project activation prerequisites through the intended runtimes.~~
  README documents the Brain prerequisites, targeted refresh/status commands, and fresh-session check.
- [x] ~~Check child permissions, delegation boundaries, and concurrent-writer ownership.~~
  Child profiles inherit permissions; global routing and worktree rules govern delegation and isolation.

### Hooks and permissions

- [x] ~~Inspect project, inherited runtime, and Git hook registration separately.~~
  User hooks exist; project hooks and active Git hooks are absent.
- [x] ~~Trace registered hooks to their canonical scripts, interpreter, and event configuration.~~
  User hook links resolve; Claude/Codex registrations match their source configurations;
  Copilot's user hook registry resolves to its canonical source. Runtime execution needs a fresh session.
- [x] ~~Compare permissions and approval settings with the intended work.~~
  The current Codex session has workspace write limits, restricted network access, and automatic
  approval review. Stored Claude/Copilot settings were inspected without copying sensitive values.
- [x] ~~Determine whether missing enforcement hooks block the selected workflow.~~
  Hooks are optional for the current single-agent workload; file boundaries and isolation depend on
  instructions. A workflow requiring mechanical enforcement would need project guards first.
- [x] ~~Check that the audit and repair approach preserves guards and permission boundaries.~~
  No permissions were widened, guards disabled, or destructive/publishing probes run.

### Git and concurrent work

- [x] ~~Resolve root, branch, HEAD, index, working changes, and worktrees.~~
  Baseline HEAD is `05ea5e3`; the index is empty and one worktree exists. Setup changes are task-owned.
- [x] ~~Assess workflow mode, isolation, integration ownership, and commit/push rules.~~
  No `.git-workflow.yml` exists; the skill defaults to branch mode. Pushing requires owner authority.
- [x] ~~Check clone-local hooks, setup instructions, and relevant remote/tracking state.~~
  Only sample Git hooks exist. `master` tracks `origin/master` and is two commits ahead at inspection.
- [x] ~~Inspect effective line-ending and encoding conventions.~~
  Mixed LF/CRLF is present; tracked VS Code settings force CRLF. No normalization was performed.

### Ignore rules, packaging, and disposable state

- [x] ~~Probe effective ignores for generated/local output and required authored files.~~
  Runtime projections and scratch are ignored; the manifest and prospective hook sources are visible.
- [x] ~~Check secret exclusions, caches, machine-specific files, and reproducibility inputs.~~
  Secret-file exclusions preserve sanitized examples. Tracked editor settings now use executable discovery.
- [x] ~~Check build exclusions independently of Git ignores.~~
  Pending rules exclude agent directories, scratch, editor configuration, workspace metadata, and `.env`.
- [x] ~~Inspect scratch ownership and clean completed audit probes.~~
  The health-check probe directory was removed; local `.tmp/` exclusion remains in place.

### Environment, verification, and handoff

- [x] ~~Confirm interpreter/tools, dependency declarations, and environment reproducibility.~~
  R 4.6.0, package imports, devtools, testthat, lintr, and roxygen2 are available. Locale warnings occur;
  some packages were built under R 4.6.1. No dependency lock exists.
- [x] ~~Read verification commands and establish the attributable baseline.~~
  Retained `Rscript -e "devtools::test()"` result: 200 passes, two radial-plot failures, one warning.
  The second pass reran `devtools::test(filter = 'plot-radial')`: 57 passes and the same two failures.
  R sources are unchanged; the full-suite result remains retained evidence.
- [x] ~~Inspect lint/editor/task configuration, metadata, license, and generated-artifact rules.~~
  `.lintr.R` loads. Obsolete editor R paths are removed. `DESCRIPTION` references a missing `LICENSE`
  file and retains a placeholder title. CI is absent and optional for this workload.
- [x] ~~Determine the minimum durable tracking/handoff surface.~~
  This live checklist is the current readiness record; a separate task board is unnecessary.

## Repairs and decisions

- [ ] Repair the two radial-plot test failures at `test-plot-radial.R:56` and `:162`.
  Owner: R implementation/testing. Verify with the targeted file, then the full suite.
- [x] ~~Replace obsolete R paths in `.vscode/settings.json` and `.vscode/tasks.json`.~~
  R extension defaults discover the current installation; terminal tasks use `R.exe` and `pwsh` on PATH.
  The editor UI launch itself remains unverified.
- [x] ~~Add secret-file ignore rules while preserving sanitized `.env.example` files.~~
  Git probes confirm `.env` secrets are ignored and sanitized examples remain visible.
- [x] ~~Exclude `.vscode/` and `csthelpers.code-workspace` from package builds.~~
  Build-rule probes also cover agent/scratch directories and `.env` files while preserving package inputs.
- [ ] Resolve the missing `LICENSE` file and placeholder package title.
  Owner: package maintainer. Confirm license intent and validate metadata before distribution.
- [ ] Decide whether scientific runs require a pinned dependency environment.
  Owner: research workflow. Choose a reproducibility target before introducing a lock system.
- [ ] Decide whether the intended workload requires project enforcement hooks.
  Owner: agent/Git workflow. Add and verify guards only if their enforcement is needed.
- [ ] Verify instruction/skill discovery and hook execution in fresh sessions for runtimes actually used.
  Owner: runtime setup. Record the runtime and observed result before checking this item.
- [ ] Commit the completed, verified repository-setup changes with task-only scope.
  Owner: Git workflow. Preserve any unrelated changes and report unresolved verification limits.

## Check evidence

- `brain status --agent-system --project . --detail`: zero failures; missing project-hook warnings.
- `git -c core.whitespace=cr-at-eol diff --check`: passed after adding the checklist.
- `Rscript -e "devtools::test(filter = 'plot-radial')"`: 57 passes, two failures; reported exit code 0.
  The test result is failing despite the process exit code. Locale and package-build-version warnings remain.
- R environment/configuration probes: required tools available; lint configuration loads; locale warnings.
- Git ignore/build-rule probes: findings recorded above; no claim of a clean release artifact.
- Second-pass setup probes: secrets ignored, examples/config visible, JSON parses, package inputs preserved.
- `R.exe --version` and fresh `pwsh -NoProfile` executable lookup: R 4.6.0 resolves successfully.

The second inspection pass was completed on 2026-10-12. Fresh-session checks remain open.
