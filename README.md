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

### Run every plate, or one plate

Each plate (qPCR run) has its own config file,
`modules/quantstudio/config/params_<runid>.yaml`, merged over the module's
`default.yaml`. The pipeline finds every `params_*.yaml` in that folder and
builds a separate copy of every step for each one. Target names end in the
run id: the file name without `params_` and `.yaml`, lower-cased, with
anything other than letters and digits replaced by `_`
(`params_iso-r1.yaml` -> `quantstudio_config_iso_r1`, ...,
`quantstudio_outputs_iso_r1`). Settings are not passed through environment
variables, because targets cannot track them.

```r
# Runs (plates) the pipeline will build, and the config file of each
labtools::discover_qpcr_runs("modules/quantstudio/config")
#> # A tibble: 3 × 2
#>   run_id   config_path
#>   <chr>    <chr>
#> 1 iso_r1   modules/quantstudio/config/params_iso-r1.yaml
#> 2 iso_r2   modules/quantstudio/config/params_iso-r2.yaml
#> 3 surv_w26 modules/quantstudio/config/params_surv-w26.yaml

# Build every plate
targets::tar_make()

# Build one plate (the R1 isolate run)
targets::tar_make(names = tidyselect::ends_with("_iso_r1"))

# What would re-run for that plate, without running it
targets::tar_outdated(names = tidyselect::ends_with("_iso_r1"))
```

Each plate keeps its own cache in `_targets/`. Editing one params file, or an
input file it points to, re-runs only that plate's steps; editing
`default.yaml` re-runs every plate. Choose run ids that do not end in another
run's id (e.g. `r1` and `iso_r1`), or `ends_with("_r1")` selects both.

Outputs go to the `output_dir` set in each config, for example
`output/quantstudio/wnv-s_iso_R1/`, so each plate keeps its own figures, CSVs
and `logs/run_*.yaml`. Two configs with the same `output_dir`, or two file
names that give the same run id, stop `tar_make()` before any target runs
(the error names the runs involved). Besides the png/pdf figures each run writes
self-contained `timecourse.html` and `overview.html` (hover a point to see the
sample name, well, timepoint, plate and Cq). The timecourse is coloured by sample
(`figures: colour: base_name`); non-detects are drawn at `figures: nd_cq` (default 40)
for display only. A name field with `group: false` (e.g. the plate `_p1`) is parsed
and shown on hover but never splits a sample.

When one plate fails (for example its params file points at a missing
results file), the other plates still build. The failing plate's targets are
marked as errored and `tar_make()` ends with `errored pipeline`. To see what
failed:

```r
# Names of the targets that errored
targets::tar_errored()

# Their error messages. The cause is usually in quantstudio_config_<runid>;
# the plate's later targets only say "could not load dependency".
targets::tar_meta(fields = error, complete_only = TRUE)
```

Fix that params file (or input file) and run `tar_make()` again. Only that
plate is rebuilt; plates that finished are skipped.

To add a plate, add a `params_<runid>.yaml`: copy an existing one, give it a
new `analysis_name` and `output_dir`, and point `results_file` and
`platemap_file` at the new files. The next `tar_make()` builds it. A settings
file downloaded from the Shiny app's bundle has the same format (it is already
named `params_<analysis name>.yaml`); edit `results_file`, `platemap_file` and
`output_dir` inside it (the app only knows the original file names), then save
it in `modules/quantstudio/config/` and run `targets::tar_make()`.

To remove a plate, delete its params file and then drop its old targets from
the cache (its files in `output/` are left alone):

```r
targets::tar_prune()
```

`run.yaml` is no longer used by the pipeline (it is not a `params_*.yaml`
file, so it is ignored) and can be deleted.

### Run one config without the pipeline

You can analyse a config interactively, outside `tar_make()`:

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
