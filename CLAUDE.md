# CLAUDE.md -- Project-Specific Instructions

## Commands
- `devtools::load_all(".")` -- load all functions interactively
- `run_qpcr_app()` -- start the qPCR Shiny app (after `load_all()`); or `shiny::runApp(run_qpcr_app(), port = 8765)`
- `targets::tar_make()` -- run the full pipeline (one branch per `modules/quantstudio/config/params_<runid>.yaml`)
- `targets::tar_make(names = tidyselect::ends_with("_<runid>"))` -- run one plate only
- `labtools::discover_qpcr_runs("modules/quantstudio/config")` -- list the plates (run ids) the pipeline will build
- `targets::tar_visnetwork()` -- visualize the pipeline DAG
- `testthat::test_local()` -- run all tests
- `devtools::document()` -- regenerate NAMESPACE from roxygen2 tags

## Data Notes
- Raw QuantStudio exports and platemaps live in `data/raw/` (gitignored, NEVER modified); expected files and
  checksums are in `data/raw/README.md`
- Classic software: one results workbook (`Results` sheet). Design & Analysis v3: use the "Standard Curve Result"
  export (the plain "Results" export has no copies). Platemap: 8x12 CSV, rows A-H, columns 1-12
- Sample names follow `CSU4964_d2` (day 2), `CSU4964_S` (stock, plotted before day 0), optional `_p1` plate
- Small test copies of real exports are in `tests/testthat/fixtures/qpcr/`
- The app's "Use example data" dataset is synthetic (no real data): `inst/extdata/example_results.xlsx` +
  `example_platemap.csv`, rebuilt by `Rscript data-raw/make_example_data.R`; tests pin it in `test-qpcr_example.R`

## Domain Context
RT-qPCR on a QuantStudio 3 for two kinds of work. (1) West Nile virus (WNV) / St. Louis encephalitis virus
(SLEV) surveillance of mosquito pools: duplex plates (WNV FAM, SLEV VIC) with standard curves
that convert Cq to genome copies. (2) Virus isolate growth time courses: a stock sample (`_S`) followed by day
samples (`_d0`, `_d2`, ...), with Cq (or copies) plotted over time. Detected = numeric Cq and Amp Status AMP (or INCONCLUSIVE with a Cq, drawn as a star:
`detection.count_inconclusive`, default true); non-detects never enter averages (McCall et al. 2014) and are only drawn at Cq 40 on the time course; copies are
shown only with a valid standard curve (MIQE, Bustin et al. 2009).
