# `tools/`: scripts run from the package's root

None ships in the package (`.Rbuildignore`).

| Script | What it does | Run it |
| --- | --- | --- |
| `test-core.R` | The core tests: each part of the package once. | after every change |
| `test.R` | Every test file, each in a process of its own. | before a change is called done |
| `check-cran.R` | `R CMD check --as-cran` with the tests CRAN runs (`cran_set` in `tests/testthat/sets.R`), which must end within its bound. Run it from an empty folder. | before a release; CI and the gate run it |
| `generate-actions.R` | Writes `R/actions-generated.R`, its help pages, the marked block of `NAMESPACE` and the actions' group in `_pkgdown.yml` from `inst/action_catalog.json`. | when the web app's action catalog changes |
| `generate-history-model.R` | Writes `R/history-model-generated.R` from `inst/history_model.schema.json`. | when the web app's history model changes |

Both JSON files are copies. Their home is the web repository, whose
`scripts/sync-shared-files.mjs` writes them here; change them there first.
