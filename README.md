# labtools

> One-line description of the scientific question.

## Quickstart

```r
# 1. Restore package environment
renv::init()

# 2. Load project functions
devtools::load_all(".")

# 3. Run the pipeline
targets::tar_make()

# 4. Visualize the dependency graph
targets::tar_visnetwork()
```

## Running the pipeline for a specific module or config

The top-level `_targets.R` loads the package with `pkgload::load_all()` and then
sources one `_targets.R` per module from `modules/<module>/`. Each module's
targets are prefixed with the module name (e.g. `quantstudio_`), and each
module reads its own config from `modules/<module>/config/`. At the moment the
only module is `quantstudio`.

### Run one module

Use `tar_make(names = ...)` to run only the targets whose names start with that
module's prefix. Targets they depend on are built too.

```r
# Run only the QuantStudio qPCR module
targets::tar_make(names = tidyselect::starts_with("quantstudio_"))

# Check what that module would re-run, without running it
targets::tar_outdated(names = tidyselect::starts_with("quantstudio_"))

# Show only that module's part of the dependency graph
targets::tar_visnetwork(names = tidyselect::starts_with("quantstudio_"))
```

To leave a module out of `tar_make()` completely, remove its line from the
`c(...)` call at the bottom of `_targets.R`.

### Run with a specific config

Each module runs from **one active config file**,
`modules/<module>/config/run.yaml`, which is merged over that module's
`default.yaml`. The pipeline tracks `run.yaml` as a file. Changing it, or any
input file it points to, re-runs only the steps that depend on what changed.
Settings are not passed through environment variables, because targets cannot
track them.

Each saved run is kept as `params_<runid>.yaml`. To run one, copy it over
`run.yaml`, then run `tar_make()`:

```r
config_dir <- "modules/quantstudio/config"

# Saved run configs available for this module
list.files(config_dir, pattern = "^params_.*\\.yaml$")
#> "params_iso-r1.yaml" "params_iso-r2.yaml" "params_surv-w26.yaml"

# Make the R1 isolate plate the active run, then build it
file.copy(file.path(config_dir, "params_iso-r1.yaml"),
          file.path(config_dir, "run.yaml"), overwrite = TRUE)
targets::tar_make(names = tidyselect::starts_with("quantstudio_"))
```

Outputs go to the `output_dir` set in that config, for example
`output/quantstudio/wnv-s_iso_R1/`. Each run therefore keeps its own figures,
CSVs and `logs/run_*.yaml`, even though the targets cache in `_targets/` only
holds the most recent run. Besides the png/pdf figures each run writes
self-contained `timecourse.html` and `overview.html` (hover a point to see the
sample name, well, timepoint, plate and Cq). The timecourse is coloured by sample
(`figures: colour: base_name`); non-detects are drawn at `figures: nd_cq` (default 40)
for display only. A name field with `group: false` (e.g. the plate `_p1`) is parsed
and shown on hover but never splits a sample.

To set up a new plate, copy an existing `params_*.yaml`, give it a new
`analysis_name` and `output_dir`, and point `results_file` and `platemap_file`
at the new files. A `run.yaml` downloaded from the Shiny app's bundle has the
same format; edit its two file paths to where the files are on your machine.

### Run one config without the pipeline

You can analyse a config interactively without changing `run.yaml`:

```r
devtools::load_all(".")
cfg <- validate_qpcr_config(load_config(
  "modules/quantstudio/config/params_iso-r1.yaml",
  defaults_path = "modules/quantstudio/config/default.yaml"
))
analysis <- analyse_qpcr_run(cfg$qpcr$results_file, cfg$qpcr$platemap_file, cfg$qpcr)
plots <- make_qpcr_plots(analysis, cfg$qpcr)
plots$timecourse
```

This run is not cached and writes no log. Use `tar_make()` for runs you want
to keep.

## Project Structure

See `project_structure.md` for the full directory layout and conventions.

## Configuration

Analysis parameters live in `config/default.yaml`. Override per-experiment
in `config/params_<runid>.yaml`.

## Testing

```r
testthat::test_local()
```
