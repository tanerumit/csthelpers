# csthelpers

## Overview
R package for climate stress testing: GCM and scenario-surface weighting, weight
evaluation, weighted impact aggregation, and climate-surface/radial plotting.
See `README.md` for the public API and repository layout. Data under `data/` and
`inst/extdata/` is reference material and out of scope unless a task targets it.

## Key Commands
Call `Rscript`, not `R` — in PowerShell `R` resolves to the `Invoke-History`
alias and the command dies with an ambiguous-parameter error.

```powershell
Rscript -e "devtools::test()"                        # full suite
Rscript -e "devtools::test(filter = 'gcm_weights')"  # one test file while iterating
Rscript -e "lintr::lint_package()"                   # lint (~1 min; see below)
Rscript -e "devtools::document()"                    # after roxygen changes
```

Both test forms go through `load_all()`. Bare
`Rscript -e "testthat::test_file(...)"` fails — it does not attach the package,
so every `compute_*` call errors with "could not find function".

`lint_package()` also scans `inst/extcode/` and `inst/examples/`, which are
exploratory scripts and carry hundreds of pre-existing findings. Judge your
change by findings in the files you touched, not by the total.

## Conventions
This is a prototype repository, not a production system: optimize for clarity
and traceability over generality.

- Keep implementations flat and direct — no wrapper layers, config objects,
  registries, or factories. Before adding a layer, ask whether it can be merged,
  flattened, or removed instead.
- Do not generalize for hypothetical future use. Solve the current problem with
  the minimum viable structure.
- Keep signatures lean: short argument lists, direct parameter passing, no
  nested config objects.
- Prefer explicit base R control flow and `for` loops over `purrr`-style or
  functional rewrites; guard clauses and early returns over deep nesting.
- Do not change exported function names, arguments, defaults, or return
  structures unless explicitly requested.
- Do not require `Suggests` packages at runtime; if unavoidable, guard with
  `requireNamespace()` and say why.
- Keep results deterministic and set seeds explicitly. Weight sums and impact
  values are pinned by explicit `tolerance =` arguments in `tests/testthat/`;
  fix the code rather than loosening a tolerance.
- Do not silently drop columns, rows, or fields, or change user-visible
  warnings and errors — report any such change.
- Roxygen on exported functions must match behavior exactly: `@param` with
  types, dimensions, units, and NA handling; `@return` with exact structure,
  classes, and fields; `@examples` minimal and fast (`\dontrun{}` for expensive
  code). Internal helpers get minimal docs.
- Tests must be deterministic — no network, large fixtures, or uncontrolled
  randomness. Cover input validation, NA handling, empty/constant series, and
  return structure.

## Workflow
- Iterate with targeted test files, then run the full suite before finishing.
- Run `lintr::lint_package()` when changes touch style-sensitive or newly added
  R code.
- Do not reformat unrelated files or make broad refactors during a focused task.
- Scratch plots and throwaway output go in `TEMP/`; delete it before finishing.
- Summarize files changed, commands run, results, and unresolved issues at the end.

## Hard Constraints
- IMPORTANT: Do not modify `data/` or `inst/extdata/` unless the task explicitly
  requires it.
- Do not hand-edit generated `man/` or `NAMESPACE`; regenerate them with
  `devtools::document()` when roxygen comments change.
- Do not edit or repair `.agents/skills/` or `.claude/skills/`; they are
  sync-managed links owned outside this repo.

## References
- `README.md` — read before adding, renaming, or removing an exported function;
  it lists the public API and the back-compat alias
  `compute_scenario_surface_weights_mvnorm()`.
- `.lintr.R` — the lint contract: 120-char lines, 2-space indent, snake_case
  objects. Read when a lint finding looks wrong.
- `DESCRIPTION` — read before touching imports; `Title` is still a placeholder.
- `tests/testthat.R` — test entrypoint.
