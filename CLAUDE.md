# CLAUDE.md -- Project-Specific Instructions

## Commands
- `targets::tar_make()` -- run the full pipeline
- `targets::tar_visnetwork()` -- visualize the pipeline DAG
- `devtools::load_all(".")` -- load all functions interactively
- `testthat::test_local()` -- run all tests
- `devtools::document()` -- regenerate NAMESPACE from roxygen2 tags

## Data Notes
- Input files: describe location and naming conventions here
- Raw data lives in `data/raw/` and is NEVER modified
- Expected raw files documented in `data/raw/README.md`

## Domain Context
<!-- One paragraph explaining the scientific question this project addresses -->
